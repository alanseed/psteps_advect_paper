"""Descriptive spectra of corrected dense motion; not latent-beta inference."""
import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil

import bson
import numpy as np

from .cases_io import atomic_json, digest
from .provenance import ensure_writable

PROBABILITIES = [.05, .25, .5, .75, .95]


def standard_spectra(field):
    """Call the rainfall API unchanged; retain signed slopes and positive exponents.

    The supplementary band fit restricts the native regression bins to 20-100 km.
    No taper, resampling, replacement binning, or vector-power pooling is used.
    """
    from pysteps_param.rain_stats_compute import power_spectrum_1D
    field = np.asarray(field, dtype=float)
    if field.shape != (2, 250, 250) or not np.isfinite(field).all():
        raise ValueError("Expected finite 2 x 250 x 250 motion field")
    result = {}
    for component, z in zip(("u", "v"), field):
        dataset, model = power_spectrum_1D(z, scale_break=None)
        native = band = native_r2 = band_r2 = None
        if model is not None:
            x = dataset.psd_bins.values
            y = dataset.psd.values
            indices = np.arange(len(x))
            use = (indices >= 2) & (indices < np.searchsorted(x, -4.0))
            native = model["beta_1"]
            prediction = native*x[use] + model["c1"]
            ss = np.sum((y[use]-y[use].mean())**2)
            native_r2 = float(1-np.sum((y[use]-prediction)**2)/ss) if ss > 0 else None
            wavelength = 1 / 10**(x / 10)
            subset = use & (wavelength >= 20) & (wavelength <= 100)
            if np.count_nonzero(subset) >= 3:
                band, intercept = np.polyfit(x[subset], y[subset], 1)
                band = float(band)
                ss = np.sum((y[subset]-y[subset].mean())**2)
                band_r2 = float(1-np.sum((y[subset]-(band*x[subset]+intercept))**2)/ss) if ss > 0 else None
        for name, beta, r2 in [("native", native, native_r2), ("band_20_100", band, band_r2)]:
            result[f"{name}_signed_{component}"] = (beta, r2)
            result[f"{name}_positive_{component}"] = (-beta if beta is not None else None, r2)
    return result


def distribution(values, events):
    """Linear sample quantiles; equal-storm weighted inverse empirical CDF."""
    values = np.array([np.nan if v is None else v for v in values], dtype=float)
    valid = np.isfinite(values)
    values, events = values[valid], np.asarray(events)[valid]
    if not len(values):
        return {"n": 0}
    ids, counts = np.unique(events, return_counts=True)
    count = dict(zip(ids, counts))
    weights = np.array([1 / count[e] for e in events])
    order = np.argsort(values)
    cdf = np.cumsum(weights[order]) / weights.sum()
    weighted = values[order][np.minimum(np.searchsorted(cdf, PROBABILITIES), len(values)-1)]
    medians = [np.median(values[events == e]) for e in ids]
    return dict(n=len(values), events=len(ids),
                time_weighted=np.quantile(values, PROBABILITIES).tolist(),
                equal_storm=weighted.tolist(),
                storm_medians=np.quantile(medians, PROBABILITIES).tolist())


def run(source, output):
    source, output = Path(source), Path(output)
    ensure_writable(output)
    output.mkdir(parents=True, exist_ok=False)
    manifest_path = source / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    verification = json.loads((source / "verification.json").read_text())
    manifest_hash = sha256(manifest_path.read_bytes()).hexdigest()
    if verification["status"] != "complete" or verification["manifest_sha256"] != digest(manifest):
        raise ValueError("Source correction not verified")
    catalogue_bytes = (source / "source_catalogue.bson").read_bytes()
    if sha256(catalogue_bytes).hexdigest() != manifest["source_catalogue_sha256"]:
        raise ValueError("Catalogue checksum differs")
    atomic_json(output / "experiment.json", dict(
        created_utc=datetime.now(timezone.utc).isoformat(), source=str(source),
        source_manifest_file_sha256=manifest_hash,
        source_manifest_canonical_sha256=digest(manifest), method=manifest["method"],
        configuration_sha256=manifest["configuration_sha256"],
        estimator="pysteps_param.rain_stats_compute.power_spectrum_1D(field, scale_break=None)",
        components=["u", "v"], definition="native signed slope: P(k) proportional to k**beta; positive exponent is minus slope",
        preprocessing="native zero-mean unit-variance normalization; no taper or plane detrending",
        eligibility="native standard deviation >= 0.1 m/s; no additional fit-quality exclusions",
        fit="native logarithmic radial bins, arithmetic bin centres, start_idx=2, end_idx=searchsorted(10log10(f), -4)",
        sensitivity="same returned spectra and native regression bins, restricted to 20-100 km",
        probabilities=PROBABILITIES, time_quantiles="numpy linear",
        equal_storm_quantiles="inverse empirical CDF; each eligible storm has total weight one",
        units="1 km grid, velocities m/s, all times UTC", source_metadata="original catalogue supplies identity only; motion from corrected checkpoint fields"))
    shutil.copyfile(__file__, output / "analysis_source.py")
    import inspect
    import pysteps_param.rain_stats_compute as rain_stats
    core_path = Path(inspect.getfile(rain_stats))
    shutil.copyfile(core_path, output / "rain_stats_compute_source.py")
    atomic_json(output / "core_source.json", dict(path=str(core_path),
                sha256=sha256(core_path.read_bytes()).hexdigest()))
    rows, missing, checksums = [], 0, []
    for doc in sorted(bson.decode_all(catalogue_bytes), key=lambda d: d["filename"]):
        key = str(doc["_id"])
        checkpoint_path = source / "checkpoints" / f"{key}.json"
        checkpoint_bytes = checkpoint_path.read_bytes()
        checkpoint = json.loads(checkpoint_bytes)
        checksums.append((key, sha256(checkpoint_bytes).hexdigest()))
        md = doc["metadata"]
        row = dict(key=key, filename=doc["filename"], storm_id=md["archive"]["storm_id"],
                   valid_time_utc=md["valid_time"].replace(tzinfo=timezone.utc).isoformat(),
                   accepted_vectors=checkpoint.get("accepted_vectors", 0), status=checkpoint["status"])
        if checkpoint["status"] == "missing":
            missing += 1
            rows.append(row)
            continue
        if checkpoint["status"] != "data":
            raise ValueError(f"Unexpected checkpoint: {key}")
        path = source / "fields" / f"{key}.npz"
        payload = path.read_bytes()
        if sha256(payload).hexdigest() != checkpoint["field_sha256"]:
            raise ValueError(f"Field checksum differs: {key}")
        with np.load(path, allow_pickle=False) as data:
            field = data["oflow"].astype(float) * .01
        for name, (beta, r2) in standard_spectra(field).items():
            row[name] = beta
            row[name + "_r2"] = r2
        rows.append(row)
        if len(rows) % 2000 == 0:
            print(f"Processed {len(rows)} catalogue records", flush=True)
    keys = sorted(set().union(*(r.keys() for r in rows)))
    with (output / "per_time.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    available = [r for r in rows if r["status"] == "data"]
    estimates = [k for k in keys if k.startswith(("native_", "band_")) and not k.endswith("_r2")]
    summary = dict(catalogue_records=len(rows), data=len(available), missing=missing,
                   events=len({r["storm_id"] for r in rows}), probabilities=PROBABILITIES,
                   checkpoint_inventory_sha256=sha256(json.dumps(checksums).encode()).hexdigest(),
                   distributions={k: distribution([r.get(k) for r in available],
                                                  [r["storm_id"] for r in available]) for k in estimates},
                   median_r2={k: float(np.median([r[k+"_r2"] for r in available if r.get(k+"_r2") is not None])) for k in estimates})
    if (len(available), missing) != (verification["outcomes"]["data"], verification["outcomes"]["missing"]):
        raise ValueError("Source inventory count mismatch")
    atomic_json(output / "summary.json", summary)
    print(json.dumps(summary, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.output)


if __name__ == "__main__":
    main()
