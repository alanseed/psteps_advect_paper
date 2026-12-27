"""Publication spectra from verified 2025 Matérn/OK motion checkpoints.

Run with the bom_cases interpreter; --render-only reuses the derived cache.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import datetime, timezone
from hashlib import sha256
import inspect
from io import BytesIO
import json
from pathlib import Path
import shutil

import bson
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysteps_param.rain_stats_compute as core

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path.home() / "data/alan/psteps_advect_data/runs"
SOURCE = RUNS / "motion_reconstruction/syd_2025_matern_ok_motion_v1"
PREVIOUS = RUNS / "paper/motion_beta/syd_2025_matern_ok_beta_standard_v2"
RAINFALL_PAPER = Path.home() / "alan/psteps_param_paper"
CACHE = ROOT / "data/motion_power_spectra_2025_v1"
OUTPUT = ROOT / "figs/motion_power_spectra_2025"


def file_hash(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def calculate(doc):
    key = str(doc["_id"])
    checkpoint_bytes = (SOURCE / "checkpoints" / (key + ".json")).read_bytes()
    checkpoint = json.loads(checkpoint_bytes)
    identity = (key, sha256(checkpoint_bytes).hexdigest())
    if checkpoint["status"] == "missing":
        return identity, None
    if checkpoint["status"] != "data":
        raise ValueError("Unexpected checkpoint status")
    payload = (SOURCE / "fields" / (key + ".npz")).read_bytes()
    if sha256(payload).hexdigest() != checkpoint["field_sha256"]:
        raise ValueError("Field checksum mismatch: " + key)
    with np.load(BytesIO(payload), allow_pickle=False) as packed:
        field = packed["oflow"].astype(float) * .01
    if field.shape != (2, 250, 250) or not np.isfinite(field).all():
        raise ValueError("Invalid motion field")
    spectra, betas, x = [], [], None
    for z in field:
        ds, model = core.power_spectrum_1D(z, scale_break=None)
        if model is None:
            spectra.append(None)
            betas.append(np.nan)
        else:
            x = ds.psd_bins.values
            spectra.append(ds.psd.values)
            betas.append(-model["beta_1"])
    return identity, (doc["filename"], doc["metadata"]["archive"]["storm_id"], x, spectra, betas)


def weighted_quantiles(values, weights, probabilities):
    order = np.argsort(values, kind="stable")
    cumulative = np.cumsum(weights[order])
    cumulative /= cumulative[-1]
    return values[order][np.minimum(np.searchsorted(cumulative, probabilities), len(values)-1)]


def build_cache(workers):
    CACHE.mkdir(parents=True, exist_ok=False)
    manifest = json.loads((SOURCE / "manifest.json").read_text())
    verification = json.loads((SOURCE / "verification.json").read_text())
    from psteps_advect.cases_io import digest
    if verification["status"] != "complete" or verification["manifest_sha256"] != digest(manifest):
        raise ValueError("Source correction not verified")
    catalogue = (SOURCE / "source_catalogue.bson").read_bytes()
    if sha256(catalogue).hexdigest() != manifest["source_catalogue_sha256"]:
        raise ValueError("Catalogue checksum mismatch")
    if file_hash(inspect.getfile(core)) != json.loads((PREVIOUS / "core_source.json").read_text())["sha256"]:
        raise ValueError("Core estimator differs from previous analysis")
    with (PREVIOUS / "per_time.csv").open() as handle:
        prior = {row["filename"]: row for row in csv.DictReader(handle)}
    docs = sorted(bson.decode_all(catalogue), key=lambda d: d["filename"])
    identities, names, storms, all_spectra, all_betas = [], [], [], [], []
    bins = None
    max_error = 0.
    missing = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (identity, result) in enumerate(pool.map(calculate, docs, chunksize=16), 1):
            identities.append(identity)
            if result is None:
                missing += 1
                if prior[docs[i-1]["filename"]]["status"] != "missing":
                    raise ValueError("Missing outcome differs")
                continue
            name, storm, x, spectra, betas = result
            if x is not None:
                if bins is not None and not np.array_equal(x, bins):
                    raise ValueError("Spectral bins differ")
                bins = x
            for c, beta in zip(("u", "v"), betas):
                old = prior[name]["native_positive_" + c]
                if bool(old) != bool(np.isfinite(beta)):
                    raise ValueError("Component eligibility differs")
                if old:
                    error = abs(beta - float(old))
                    max_error = max(error, max_error)
                    if error > 1e-10:
                        raise ValueError("Slope differs from archived estimate")
            names.append(name)
            storms.append(storm)
            all_spectra.append(spectra)
            all_betas.append(betas)
            if i % 2000 == 0:
                print(f"Verified and recalculated {i}/{len(docs)} records", flush=True)
    assert bins is not None
    spectra_array = np.array([[np.full(len(bins), np.nan) if z is None else z for z in pair]
                              for pair in all_spectra])
    summary = json.loads((PREVIOUS / "summary.json").read_text())
    inventory = sha256(json.dumps(identities).encode()).hexdigest()
    if inventory != summary["checkpoint_inventory_sha256"]:
        raise ValueError("Checkpoint inventory differs from previous analysis")
    if (len(names), missing, len(set(storms))) != (23112, 22, 107):
        raise ValueError("Population differs")
    np.savez_compressed(CACHE / "spectra.npz", log_frequency_db=bins,
                        log_power_db=spectra_array, positive_beta=np.array(all_betas),
                        filenames=np.array(names), storms=np.array(storms))
    shutil.copyfile(__file__, CACHE / "figure_source.py")
    shutil.copyfile(inspect.getfile(core), CACHE / "rain_stats_compute_source.py")
    write_json(CACHE / "verification.json", dict(status="complete", available=len(names),
        missing=missing, storms=len(set(storms)), maximum_archived_beta_error=max_error,
        checkpoint_inventory_sha256=inventory, spectra_sha256=file_hash(CACHE / "spectra.npz"),
        source_manifest_sha256=file_hash(SOURCE / "manifest.json"),
        catalogue_sha256=sha256(catalogue).hexdigest(), core_source_sha256=file_hash(inspect.getfile(core)),
        previous_summary_sha256=file_hash(PREVIOUS / "summary.json")))


def render():
    verification = json.loads((CACHE / "verification.json").read_text())
    if verification["status"] != "complete" or file_hash(CACHE / "spectra.npz") != verification["spectra_sha256"]:
        raise ValueError("Incomplete or altered spectrum cache")
    previous = json.loads((PREVIOUS / "summary.json").read_text())
    with np.load(CACHE / "spectra.npz", allow_pickle=False) as data:
        x, spectra, betas, storms = [data[key] for key in
            ("log_frequency_db", "log_power_db", "positive_beta", "storms")]
    # Match the rainfall paper: |FFT(z)|^2 / M^2, M = total pixel count.
    # The frozen cache retains the unscaled native API output.
    pixel_count = 250 * 250
    spectra = spectra - 20*np.log10(pixel_count)
    k = 10**(x/10)
    wavelength = 1/k
    visible = k <= .5
    fit = (np.arange(len(x)) >= 2) & (np.arange(len(x)) < np.searchsorted(x, -4.))
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), sharex=True, sharey=True, layout="constrained")
    rows, details = [], {}
    for ci, (component, ax) in enumerate(zip(("u", "v"), axes)):
        eligible = np.isfinite(betas[:, ci])
        events = storms[eligible]
        ids, counts = np.unique(events, return_counts=True)
        count = dict(zip(ids, counts))
        weights = np.array([1/count[e] for e in events])
        q1, median_beta, q3 = weighted_quantiles(betas[eligible, ci], weights, [.25, .5, .75])
        expected = previous["distributions"]["native_positive_"+component]["equal_storm"][1:4]
        np.testing.assert_allclose([q1, median_beta, q3], expected, atol=1e-12, rtol=0)
        quartile_db = np.array([weighted_quantiles(z, weights, [.25, .5, .75])
                                for z in spectra[eligible, ci].T])
        low, power, high = (10**(quartile_db/10)).T
        median_db = quartile_db[:, 1]
        # Anchor the median-beta reference by its least-squares intercept in log power.
        intercept = np.mean(median_db[fit] + median_beta*x[fit])
        reference = 10**((intercept-median_beta*x)/10)
        ax.fill_between(wavelength[visible], low[visible], high[visible], color="0.82", label="Observed spectra: 25th–75th percentiles", zorder=1)
        ax.plot(wavelength[visible], power[visible], color="black", lw=1.5, label="Median reconstructed spectrum", zorder=3)
        ax.plot(wavelength[fit], reference[fit], color="0.25", ls="--", lw=1.3,
                label=r"Median-$\beta$ power law", zorder=4)
        for edge in (wavelength[fit].min(), wavelength[fit].max()):
            ax.axvline(edge, color="0.65", lw=.7, ls=":", zorder=0)
        ax.set(xscale="log", yscale="log", xlabel="Wavelength (km)",
               title=f"({'ab'[ci]}) ${component.upper()}$ component")
        ax.text(.04, .06, f"Median $\\beta$ = {median_beta:.2f}",
                transform=ax.transAxes, fontsize=9)
        ax.grid(which="major", color="0.92", lw=.5)
        details[component] = dict(eligible=int(eligible.sum()), storms=len(ids),
            q1=float(q1), median=float(median_beta), q3=float(q3), reference_intercept_db=float(intercept))
        for j in range(len(k)):
            rows.append([component, k[j], 1/k[j], int(fit[j]), int(visible[j]), power[j],
                         reference[j] if fit[j] else "", low[j], high[j]])
    axes[0].set_xlim(125, 2)
    axes[0].set_xticks([100, 50, 20, 10, 5, 2], labels=["100", "50", "20", "10", "5", "2"])
    axes[0].set_ylabel("Normalised radial power (per Fourier mode)")
    axes[1].legend(frameon=False, fontsize=7.4, loc="upper right")
    for extension in ("pdf", "png", "svg"):
        fig.savefig(OUTPUT.with_suffix("."+extension), dpi=400)
    plt.close(fig)
    csv_path = OUTPUT.with_name(OUTPUT.name+"_curves.csv")
    with csv_path.open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["component", "frequency_cycles_per_km", "wavelength_km", "native_fit_bin", "displayed_bin",
                         "median_normalised_power", "median_beta_reference", "observed_power_p25", "observed_power_p75"])
        writer.writerows(rows)
    caption = (
        "Normalised radially averaged isotropic power spectra of reconstructed rainfall-advection "
        "velocity components for 107 selected Sydney storms in 2025: (a) U and (b) V. "
        "Accepted Lucas–Kanade feature vectors were interpolated to a 250 × 250 grid at 1-km spacing "
        "using Matérn ordinary kriging. Each component field was centred and divided by its own "
        "standard deviation before applying the pysteps_param power_spectrum_1D estimator. "
        "Squared FFT amplitudes are divided by the square of the number of pixels, so power "
        "summed over the complete two-dimensional Fourier plane is one, matching the rainfall-paper "
        "normalisation. This scaling is applied before calculating spectral quantiles. Radial "
        "bins average Fourier-mode power over all directions; they do not sum annular energy. "
        "Wavelength is the reciprocal of radial frequency and decreases from left to right; "
        "only frequencies at or below the axial Nyquist frequency are displayed (wavelengths "
        "at least 2 km). No taper, padding or additional smoothing is applied. "
        "Solid black curves are pointwise weighted medians of the returned spectra; grey shading "
        "shows their pointwise weighted 25th–75th percentiles, describing variability in the "
        "observed reconstructed spectra rather than uncertainty in a fitted power law. Each storm "
        "has equal total weight, divided equally among its eligible five-minute fields. Of 23,134 "
        "catalogue records, 23,112 contain motion fields and 22 are explicitly missing; the native "
        "0.1 m/s component-standard-deviation threshold leaves 23,087 U and 23,088 V spectra. "
        "Dashed lines show P(k) proportional to k^{-beta}, with positive beta equal to the weighted "
        "median of individual-field estimates: U, 2.736; V, 2.754. These are not fits to the "
        "median spectrum. The grey envelopes are descriptive interquartile ranges, not confidence "
        "intervals. The median-beta reference amplitude minimises squared log-power "
        "differences from the median spectrum over that interval. Vertical dotted lines delimit "
        "the unchanged native regression interval (wavelength-bin centres 2.59–82.54 km). "
        "The smooth structure and steeper spectra at wavelengths above approximately 20 km are "
        "affected by interpolation of sparse LK features onto the regular grid, whose contribution "
        "cannot readily be separated from the underlying motion. LK estimation and finite-domain "
        "Fourier boundary effects also influence these spectra. The results provide descriptive "
        "support for a power-law synthetic-motion model and representative beta near 2.7; they "
        "do not identify the latent-motion spectrum or validate its beta distribution."
    )
    OUTPUT.with_name(OUTPUT.name+"_caption.txt").write_text(caption+"\n")
    write_json(OUTPUT.with_name(OUTPUT.name+"_provenance.json"), dict(
        created_utc=datetime.now(timezone.utc).isoformat(), source=str(SOURCE), previous=str(PREVIOUS),
        cache=str(CACHE), verification=verification, components=details,
        fit_wavelength_km=[float(1/k[fit].max()), float(1/k[fit].min())],
        x_axis="wavelength_km, logarithmic, decreasing left to right",
        shading="pointwise weighted 25th and 75th percentiles of observed reconstructed spectral power",
        weighting="equal storm, inverse weighted empirical CDF",
        normalisation="z=(field-mean)/population_sd; full-plane mode power=abs(FFT(z))**2/M**2; M=62500 pixels; full-plane sum=1",
        cached_power="native unscaled log power; subtract 20*log10(M) before quantiles and plotting",
        displayed_frequency_max_cycles_per_km=.5,
        rainfall_paper_reference={str(path):file_hash(path) for path in (
            RAINFALL_PAPER / "workflows/illustrate_power_spectra.py",
            RAINFALL_PAPER / "workflows/summarize_power_spectra.py")},
        estimator="pysteps_param.rain_stats_compute.power_spectrum_1D(field, scale_break=None)",
        figure_script_sha256=file_hash(__file__), plotted_curves_sha256=file_hash(csv_path),
        artifacts_sha256={extension:file_hash(OUTPUT.with_suffix('.'+extension)) for extension in ('pdf','png','svg')},
        caption_sha256=file_hash(OUTPUT.with_name(OUTPUT.name+"_caption.txt"))))
    print("Figure complete:", OUTPUT, details, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--render-only", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Positive worker count required")
    if not args.render_only:
        build_cache(args.workers)
    render()


if __name__ == "__main__":
    main()
