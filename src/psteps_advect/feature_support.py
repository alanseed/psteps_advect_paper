"""Fixed-origin box occupancy of archived accepted LK feature locations."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import shutil

import numpy as np

from .cases_io import ResearchStore, atomic_json, canonical, digest
from .provenance import ensure_writable

SCALES_KM = (5, 10, 25, 50)
FIGS = Path(__file__).resolve().parents[2] / "figs"
DEFAULT_ARCHIVE = (Path.home() / "data/alan/psteps_advect_data/runs/paper/"
                   "feature_support/syd_2025_support_v1")
AVAILABLE = {"vectors", "no_features", "no_tracks", "all_rejected"}


def domain_geometry(domain):
    """Convert the stored first-cell centres to the rectangular cell-edge origin."""
    spacing = float(domain["p_size"])
    shape = np.array([domain["n_cols"], domain["n_rows"]], dtype=float)
    centres = np.array([domain["start_x"], domain["start_y"]], dtype=float)
    if (not np.isfinite(spacing) or spacing <= 0 or not np.isfinite(shape).all()
            or np.any(shape <= 0) or np.any(shape != np.floor(shape))
            or not np.isfinite(centres).all()):
        raise ValueError("Invalid domain geometry")
    return {"origin_m": (centres - spacing / 2).tolist(),
            "size_km": (shape * spacing / 1000).tolist()}


def occupancy(xy_km, size_km, scales=SCALES_KM):
    """Count distinct complete boxes, using domain-edge-relative coordinates.

    Half-open boxes assign an internal boundary to the box on its positive
    side. Points in uncounted partial edge strips remain valid domain points.
    Invalid coordinates are errors, never clipped into an occupied box.
    """
    xy = np.asarray(xy_km, dtype=float)
    size = np.asarray(size_km, dtype=float)
    if (xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all()
            or size.shape != (2,) or not np.isfinite(size).all()
            or np.any(size <= 0)):
        raise ValueError("Invalid coordinates or domain")
    if np.any(xy < 0) or np.any(xy >= size):
        raise ValueError("Feature outside the half-open domain footprint")
    result = {}
    for scale in scales:
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("Box size must be finite and positive")
        shape = np.floor(size / scale).astype(int)
        total = int(np.prod(shape))
        inside = np.all(xy < shape * scale, axis=1)
        index = np.floor(xy[inside] / scale).astype(int)
        occupied = int(len(np.unique(index, axis=0)))
        result[str(scale)] = {"total": total, "occupied": occupied,
                              "fraction": occupied / total if total else None}
    return result


def describe(values):
    """Equal-time quantiles; zeros are observations and None is unavailable."""
    data = np.asarray([v for v in values if v is not None], dtype=float)
    if not len(data):
        return {"n": 0, **{k: None for k in ("p10", "q25", "median", "q75", "p90", "iqr")}}
    q = np.quantile(data, [.1, .25, .5, .75, .9])
    return {"n": len(data), **dict(zip(("p10", "q25", "median", "q75", "p90"), q.tolist())),
            "iqr": float(q[3] - q[1])}


def event_summaries(rows, storm_ids):
    grouped = defaultdict(list)
    for row in rows:
        if row["storm_id"] not in storm_ids:
            raise ValueError("Pair outside source storm population")
        grouped[row["storm_id"]].append(row)
    events = []
    for storm in storm_ids:
        group = grouped[storm]
        available = [r for r in group if r["support_status"] == "available"]
        events.append({"storm_id": storm, "pairs": len(group),
                       "available": len(available), "unavailable": len(group) - len(available),
                       "zero_features": sum(r["n_accepted"] == 0 for r in available),
                       "n_accepted": describe(r["n_accepted"] for r in available),
                       "occupancy": {str(b): describe(r[f"fraction_{b}km"] for r in group)
                                     for b in SCALES_KM}})
    return events


def _load_locations(store, record, domain):
    raw = store.fs.get(record["payload_id"]).read()
    if sha256(raw).hexdigest() != record["payload_sha256"]:
        raise ValueError("Sparse payload checksum mismatch")
    with np.load(BytesIO(raw), allow_pickle=False) as arrays:
        if sorted(arrays.files) != record["array_names"]:
            raise ValueError("Sparse array inventory mismatch")
        xy = arrays["xy"].astype(float)
        projected = arrays["projected_xy_m"].astype(float)
        rejected = arrays["outlier_mask"]
    n = record["counts"]["tracked"]
    if (xy.shape != (n, 2) or projected.shape != xy.shape or rejected.shape != (n,)
            or rejected.dtype != np.dtype(bool) or not np.isfinite(xy).all()
            or not np.isfinite(projected).all()):
        raise ValueError("Invalid sparse coordinate/mask arrays")
    if record.get("coordinate_convention") != "x_column_y_row; rows_increase_projected_y":
        raise ValueError("Unknown source coordinate convention")
    expected = xy * domain["p_size"] + [domain["start_x"], domain["start_y"]]
    if not np.allclose(projected, expected, atol=1e-7, rtol=0):
        raise ValueError("Projected/source coordinates disagree")
    accepted = ~rejected
    if (int(accepted.sum()) != record["counts"]["accepted"]
            or int(rejected.sum()) != record["counts"]["rejected_outlier"]):
        raise ValueError("Accepted/rejected counts disagree")
    geom = domain_geometry(domain)
    # Source xy is the feature's source location, not its advected endpoint.
    return (projected[accepted] - geom["origin_m"]) / 1000


def make_row(record, xy, geometry):
    """Keep a source outcome for every time, including unavailable inputs."""
    row = {"storm_id": str(record["storm_id"]), "valid_time": str(record["valid_time"]),
           "source_outcome": record["outcome"], "support_status": "unavailable",
           "n_accepted": None}
    for b in SCALES_KM:
        row.update({f"total_{b}km": None, f"occupied_{b}km": None, f"fraction_{b}km": None})
    if record["outcome"] == "unavailable":
        if xy is not None:
            raise ValueError("Unavailable pair cannot supply measured support")
        return row
    if record["outcome"] not in AVAILABLE or xy is None:
        raise ValueError("Unsupported source outcome")
    row.update(support_status="available", n_accepted=len(xy))
    if (record["outcome"] == "vectors") != (len(xy) > 0):
        raise ValueError("Source outcome and accepted count disagree")
    for b, stats in occupancy(xy, geometry["size_km"]).items():
        for key, value in stats.items():
            row[f"{key}_{b}km"] = value
    return row


def _write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def analyse(db, run_id, out, *, pilot=False):
    """Read-only source collection; pilot reads one vector pair in six storms."""
    out = Path(out)
    ensure_writable(out)
    run = db.runs.find_one({"_id": run_id})
    if run is None or run["status"] != "complete":
        raise ValueError("Completed source LK run required")
    manifest = run["manifest"]
    if digest(manifest) != run["manifest_sha256"]:
        raise ValueError("Source manifest checksum mismatch")
    domain = manifest["domain"]
    if manifest.get("row_orientation") != "ascending_projected_y":
        raise ValueError("Unsupported domain row orientation")
    geometry = domain_geometry(domain)
    storms = manifest["storm_ids"]
    if len(set(storms)) != len(storms):
        raise ValueError("Duplicate source storms")
    query = {"run_id": run_id}
    if pilot:
        storms = [storms[i] for i in np.unique(np.linspace(0, len(storms)-1, min(6, len(storms))).astype(int))]
        records = [db.pairs.find_one({**query, "storm_id": s, "outcome": "vectors"},
                                    sort=[("valid_time", 1)]) for s in storms]
        if any(r is None for r in records):
            raise ValueError("Pilot storm has no vector outcome")
    else:
        records = db.pairs.find(query).sort([("storm_id", 1), ("valid_time", 1)])
    out.mkdir(parents=True, exist_ok=False)
    atomic_json(out / "status.json", {"state": "running"})
    settings = {"schema_version": 1, "method": "fixed_origin_box_occupancy_v1",
                "source_run": run_id, "source_manifest_sha256": run["manifest_sha256"],
                "domain": domain, "geometry": geometry, "scales_km": SCALES_KM,
                "primary_scale_km": 10, "pilot": pilot,
                "origin_convention": "lower cell edge = start centre minus half pixel",
                "locations": "accepted_source_pre_decluster_pre_interpolation",
                "boundary": "half_open_complete_boxes_only",
                "event_weighting": "equal_available_valid_time_including_zero_features"}
    atomic_json(out / "experiment.json", settings)
    shutil.copy2(__file__, out / "feature_support_source.py")
    store = ResearchStore(db)
    rows, inventory, seen, example_candidates = [], [], set(), []
    outcomes = Counter()
    independent_checks = 0
    for i, record in enumerate(records):
        identity = (str(record["storm_id"]), str(record["valid_time"]))
        if identity in seen:
            raise ValueError("Duplicate source pair")
        seen.add(identity)
        outcomes[record["outcome"]] += 1
        xy = None if record["outcome"] == "unavailable" else _load_locations(store, record, domain)
        row = make_row(record, xy, geometry)
        rows.append(row)
        inventory.append({"storm_id": identity[0], "valid_time": identity[1],
                          "source_pair_id": str(record["_id"]), "outcome": record["outcome"],
                          "payload_id": str(record.get("payload_id")),
                          "payload_sha256": record.get("payload_sha256"),
                          "counts": record.get("counts")})
        if xy is not None:
            # An independent histogram implementation checks one pair per storm.
            # It uses physical bin edges, rather than floor/unique box indices.
            if not any(c["row"]["storm_id"] == row["storm_id"] for c in example_candidates):
                for b in SCALES_KM:
                    shape = np.floor(np.asarray(geometry["size_km"]) / b).astype(int)
                    inside = np.all(xy < shape*b, axis=1)
                    hist = np.histogram2d(xy[inside, 0], xy[inside, 1],
                                          bins=[np.arange(shape[0]+1)*b, np.arange(shape[1]+1)*b])[0]
                    if np.count_nonzero(hist) != row[f"occupied_{b}km"]:
                        raise ValueError("Independent histogram occupancy mismatch")
                independent_checks += 1
                example_candidates.append({"row": row, "xy": xy.copy()})
        if (i+1) % 4000 == 0:
            print(f"Feature support: {i+1} source pairs", flush=True)
    if not pilot and (len(rows) != run["pairs"] or dict(outcomes) != run["outcomes"]):
        raise ValueError("Source outcome/population mismatch")
    current = db.runs.find_one({"_id": run_id})
    if (current["status"] != "complete" or current["manifest_sha256"] != run["manifest_sha256"]
            or current["pairs"] != run["pairs"] or current["outcomes"] != run["outcomes"]):
        raise ValueError("Source publication changed")
    events = event_summaries(rows, storms)
    if any(not e["pairs"] for e in events):
        raise ValueError("Missing source storm")
    _write_csv(out / "per_time.csv", rows)
    atomic_json(out / "per_event.json", events)
    flat_events = []
    for event in events:
        flat = {k: event[k] for k in ("storm_id", "pairs", "available", "unavailable", "zero_features")}
        for b, stats in event["occupancy"].items():
            flat.update({f"fraction_{b}km_{key}": val for key, val in stats.items()})
        flat.update({f"n_accepted_{key}": val for key, val in event["n_accepted"].items()})
        flat_events.append(flat)
    _write_csv(out / "per_event.csv", flat_events)
    atomic_json(out / "source_inventory.json", inventory)
    # Fixed selection from first available pair per storm: low/middle/high f10.
    # These illustrate geometry only and do not estimate its annual frequency.
    ordered = sorted(example_candidates, key=lambda c: (c["row"]["fraction_10km"], c["row"]["storm_id"]))
    indices = np.unique(np.array([0, (len(ordered)-1)//2, len(ordered)-1]))
    examples = [ordered[i] for i in indices] if ordered else []
    np.savez_compressed(out / "examples.npz", **{f"xy_{i}": e["xy"] for i, e in enumerate(examples)})
    summary = {"settings": settings, "pairs": len(rows), "storms": len(events),
               "source_outcomes": dict(outcomes),
               "available": sum(r["support_status"] == "available" for r in rows),
               "zero_features": sum(r["n_accepted"] == 0 for r in rows),
               "accepted_vectors": sum(r["n_accepted"] or 0 for r in rows),
               "fraction_by_time": {str(b): describe(r[f"fraction_{b}km"] for r in rows) for b in SCALES_KM},
               "event_medians": {str(b): describe(e["occupancy"][str(b)]["median"] for e in events) for b in SCALES_KM},
               "examples": [e["row"] for e in examples],
               "independent_histogram_fields": independent_checks,
               "source_inventory_sha256": digest(inventory)}
    atomic_json(out / "summary.json", summary)
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in out.iterdir()
              if p.is_file() and p.name != "status.json"}
    atomic_json(out / "verification.json", {"file_sha256": hashes,
                "payload_checksums_verified": len(rows)-outcomes["unavailable"],
                "independent_histogram_fields": independent_checks})
    atomic_json(out / "status.json", {"state": "complete", "pairs": len(rows), "storms": len(events)})
    return summary


def render(archive, figdir=FIGS):
    """Render saved descriptors; no database queries or scientific refitting."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    archive, figdir = Path(archive), Path(figdir)
    ensure_writable(figdir)
    checks = json.loads((archive / "verification.json").read_text())
    for name, checksum in checks["file_sha256"].items():
        if sha256((archive/name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Archive checksum mismatch: {name}")
    summary = json.loads((archive / "summary.json").read_text())
    with (archive / "per_time.csv").open() as f:
        rows = list(csv.DictReader(f))
    figdir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})
    written = []

    def save(fig, name, caption):
        fig.tight_layout()
        for suffix in ("pdf", "png"):
            path = figdir/f"{name}.{suffix}"
            fig.savefig(path, dpi=400)
            written.append(path)
        plt.close(fig)
        path = figdir/f"{name}_caption.txt"
        path.write_text(caption+"\n")
        written.append(path)

    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9))
    vals = np.array([float(r["fraction_10km"]) for r in rows if r["support_status"] == "available"])
    axes[0].hist(vals, bins=np.linspace(0, 1, 26), density=True, color="0.65", edgecolor="white")
    axes[0].set(xlabel="10-km occupied fraction", ylabel="Density", xlim=(0, 1))
    all_vals = [np.array([float(r[f"fraction_{b}km"]) for r in rows if r["support_status"] == "available"])
                for b in SCALES_KM]
    q = np.array([np.quantile(v, [.1, .25, .5, .75, .9]) for v in all_vals])
    axes[1].fill_between(SCALES_KM, q[:, 0], q[:, 4], color="0.9")
    axes[1].fill_between(SCALES_KM, q[:, 1], q[:, 3], color="0.7")
    axes[1].plot(SCALES_KM, q[:, 2], "ko-", ms=3)
    axes[1].set(xlabel="Box side (km)", ylabel="Occupied fraction", ylim=(0, 1), xticks=SCALES_KM)
    for label, ax in zip(("(a)", "(b)"), axes):
        ax.text(.03, .96, label, transform=ax.transAxes, va="top")
    mode = "Six-pair engineering pilot" if summary["settings"]["pilot"] else "Sydney 2025 qualifying-storm population"
    common = (f"{mode}: {summary['storms']} storms, {summary['pairs']:,} planned pairs, "
              f"{summary['available']:,} available support records and "
              f"{summary['source_outcomes'].get('unavailable', 0)} unavailable pairs. "
              "Accepted source feature locations precede declustering/interpolation. Boxes are anchored at "
              "the lower cell-edge domain origin; only complete boxes count. "
              "Denominators are 2500, 625, 100 and 25 at 5, 10, 25 and 50 km. "
              "Unavailable tracking is excluded; valid zero-feature support would contribute zero. ")
    save(fig, "lk_feature_support_occupancy", "LK feature support. (a) Equal-valid-time density of the "
         "primary 10-km occupied fraction (bin width 0.04). (b) Median occupancy across valid times "
         "at four scales; dark/light shading spans the interquartile/10th–90th percentile ranges. "
         "Connecting lines guide the eye; bands describe population variation, not confidence intervals. "
         "Longer events contribute more times. "+common)
    with np.load(archive/"examples.npz", allow_pickle=False) as arrays:
        examples = summary["examples"]
        fig, axes = plt.subplots(1, len(examples), figsize=(7.1, 2.8), squeeze=False)
        size = np.array(summary["settings"]["geometry"]["size_km"])
        for i, (ax, row) in enumerate(zip(axes[0], examples)):
            xy = arrays[f"xy_{i}"]
            ax.scatter(xy[:, 0], xy[:, 1], s=3, c="black", linewidths=0, zorder=3)
            for v in np.arange(0, size[0]+1e-9, 10):
                ax.axvline(v, color="0.82", lw=.35)
            for v in np.arange(0, size[1]+1e-9, 10):
                ax.axhline(v, color="0.82", lw=.35)
            ax.set(xlim=(0, size[0]), ylim=(0, size[1]), aspect="equal", xlabel="Domain x (km)",
                   xticks=[0, 125, 250], yticks=[0, 125, 250])
            ax.text(.03, .97, f"({chr(97+i)})", transform=ax.transAxes, va="top")
        axes[0, 0].set_ylabel("Domain y (km)")
    details = "; ".join(f"({chr(97+i)}) {r['valid_time']} UTC, N={r['n_accepted']}, "
                        f"f10={r['fraction_10km']:.4f}" for i, r in enumerate(examples))
    save(fig, "lk_feature_support_examples", "Accepted LK locations and the fixed 10-km box grid. "+details+
         ". Examples are the low, middle and high 10-km occupancy ranks among the first available "
         "pair per storm, ordered deterministically; they illustrate geometry, not population terciles. "+common)
    atomic_json(figdir/"lk_feature_support_figures.json", {
        "archive": str(archive.resolve()), "summary_sha256": sha256((archive/"summary.json").read_bytes()).hexdigest(),
        "render_source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "outputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in written}})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default="syd_2025_fixed_lk_v1")
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--fig-dir", type=Path, default=FIGS)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--render-only", action="store_true")
    args = parser.parse_args(argv)
    if not args.render_only:
        from pysteps_param import get_db
        summary = analyse(get_db(target_db="BOM_advection"), args.run_id, args.archive, pilot=args.pilot)
        print(canonical({k: summary[k] for k in ("pairs", "storms", "available", "zero_features", "accepted_vectors")}))
    render(args.archive, args.fig_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
