"""Export and illustrate completed E1 metadata without further database writes."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from psteps_advect.cases_io import atomic_json
from psteps_advect.event_characterisation import scalar_values
from psteps_advect.provenance import ensure_writable


def csv_write(path, rows):
    names = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=names)
        writer.writeheader()
        writer.writerows(rows)


def report(archive, figures):
    archive, figures = Path(archive), Path(figures)
    ensure_writable(archive)
    ensure_writable(figures)
    checks = json.loads((archive/"verification.json").read_text())
    for name, checksum in checks["files"].items():
        if sha256((archive/name).read_bytes()).hexdigest() != checksum:
            raise ValueError("Source analysis archive checksum mismatch")
    docs = [json.loads(line) for line in (archive/"per_time.jsonl").read_text().splitlines()]
    events = [json.loads(line) for line in (archive/"per_event.jsonl").read_text().splitlines()]
    summary = json.loads((archive/"summary.json").read_text())
    rows = [{"run_id": d["run_id"], "source_pair_id": d["source_pair_id"], "storm_id": d["storm_id"],
             "valid_time_utc": d["valid_time"], "source_outcome": d["source_outcome"],
             "lk_status": d["lk"]["status"], "global_status": d["global_motion"]["status"],
             "global_u_raw": d["global_motion"]["u"], "global_v_raw": d["global_motion"]["v"],
             "global_correlation_raw": d["global_motion"].get("correlation"),
             **{f"count_{k}": v for k, v in (d["counts"] or {}).items()}, **scalar_values(d)} for d in docs]
    csv_write(archive/"per_time.csv", rows)
    event_rows = []
    for e in events:
        r = {k: e[k] for k in ("storm_id", "start", "end", "span_hours", "split", "pairs", "zero_features")}
        for key, stats in e["statistics"].items():
            r.update({key+"_"+k: v for k, v in stats.items()})
        r.update({"tercile_"+k: v["tercile"] for k, v in e.get("strata", {}).items()})
        event_rows.append(r)
    csv_write(archive/"per_event.csv", event_rows)
    atomic_json(archive/"environment_selection.json", {"strata": summary["strata"],
                "candidate_environments": summary["candidate_environments"],
                "note": "Source environments for review, not approval of synthetic trials; old split is descriptive."})
    values = {k: [r[k] for r in rows if r.get(k) is not None]
              for k in ("lk_mean_u", "lk_mean_v", "lk_sd_u", "lk_sd_v", "lk_corr_uv",
                         "global_u", "global_v", "global_speed", "rms_departure_m_s", "occupancy_10km")}
    distributions = {k: {"n": len(v), "p10": float(np.quantile(v, .1)), "median": float(np.median(v)),
                          "p90": float(np.quantile(v, .9))} for k, v in values.items() if v}
    monthly = []
    for month in range(1, 13):
        subset = [r for r in rows if int(r["valid_time_utc"][5:7]) == month]
        item = dict(month=month, planned_pairs=len(subset), distinct_storms=len({r["storm_id"] for r in subset}),
                    available_lk=sum(r["n_accepted"] is not None for r in subset),
                    credible_global=sum(r["global_status"] == "available" for r in subset))
        for key in values:
            v = [r[key] for r in subset if r.get(key) is not None]
            item[key+"_median"] = float(np.median(v)) if v else None
        monthly.append(item)
    csv_write(archive/"monthly_summary.csv", monthly)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})
    figures.mkdir(parents=True, exist_ok=True)
    files = []

    def save(fig, name, caption):
        fig.tight_layout()
        for suffix in ("pdf", "png"):
            path = figures/f"{name}.{suffix}"
            fig.savefig(path, dpi=400)
            files.append(path)
        plt.close(fig)
        path = figures/f"{name}_caption.txt"
        path.write_text(caption+"\n")
        files.append(path)

    common = (f"Sydney 2025 qualifying-storm population: {summary['storms']} storms and "
              f"{summary['pairs']:,} planned pairs. Projected U/V describe rainfall apparent motion, "
              "not wind. Global motion is a whole-image translation estimate; local statistics sample "
              "accepted LK features before declustering/interpolation. No latent beta is estimated. ")
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.1))
    clipped = {}
    for i, (component, ax) in enumerate(zip(("u", "v"), axes)):
        paired = np.array([(d["global_motion"][component], d["lk"]["mean_"+component]) for d in docs
                           if d["global_motion"]["credible"] and d["lk"]["mean_"+component] is not None])
        # One display range for both methods, all values remain in metadata/scores.
        bounds = np.quantile(paired, [.001, .999])
        pad = .05*max(1, bounds[1]-bounds[0])
        low, high = bounds[0]-pad, bounds[1]+pad
        inside = np.all((paired >= low) & (paired <= high), axis=1)
        clipped[component] = dict(total=len(paired), outside_display=int((~inside).sum()),
                                  limits_m_s=[float(low), float(high)])
        ax.hexbin(paired[inside, 0], paired[inside, 1], gridsize=45, mincnt=1, bins="log", cmap="Greys")
        ax.plot([low, high], [low, high], color="0.5", ls="--", lw=.8)
        ax.set(xlabel=f"Global {component.upper()} (m/s)", ylabel=f"Mean LK {component.upper()} (m/s)",
               xlim=(low, high), ylim=(low, high), aspect="equal")
        ax.text(.03, .96, f"({chr(97+i)})", transform=ax.transAxes, va="top")
    save(fig, "e1_local_global_motion", "Local and global apparent motion. (a) U and (b) V; hexagon "
         "darkness indicates logarithmic valid-time counts; dashed lines denote equality. "
         "Only credible global estimates with available LK means enter. Display ranges use pooled "
         "0.1–99.9% component quantiles plus 5% padding; all data remain in stored statistics. "
         +"; ".join(f"{k.upper()}: {v['total']:,} pairs, {v['outside_display']} outside display" for k, v in clipped.items())+
         ". Agreement is not accuracy against latent truth. "+common)
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9))
    vals = [d["lk"]["corr_uv"] for d in docs if d["lk"]["corr_uv"] is not None]
    axes[0].hist(vals, bins=np.linspace(-1, 1, 31), density=True, color="0.65", edgecolor="white")
    axes[0].set(xlabel="Within-field U–V correlation", ylabel="Density", xlim=(-1, 1))
    for c, style in (("u", "-"), ("v", "--")):
        v = np.sort(values["lk_sd_"+c])
        axes[1].plot(v, np.arange(1, len(v)+1)/len(v), color="black", ls=style, label=c.upper())
    high = max(float(np.quantile(values["lk_sd_"+c], .995)) for c in ("u", "v"))
    axes[1].set(xlabel="Component spatial SD (m/s)", ylabel="Cumulative fraction", xlim=(0, high), ylim=(0, 1))
    axes[1].legend(frameon=False)
    for i, ax in enumerate(axes):
        ax.text(.03, .96, f"({chr(97+i)})", transform=ax.transAxes, va="top")
    save(fig, "e1_motion_variability", "LK component dependence and spatial variability. "
         "(a) Equal-time density of within-field U–V correlation; zero/one-vector and constant-component "
         "undefined correlations are excluded. (b) Empirical CDFs of population component SDs "
         "(U solid, V dashed); singleton variability is undefined. The right display limit is the "
         "larger component 99.5th percentile; full tails remain in the CDF calculation and archive. "
         "These are physical feature-sampled statistics, not within-field standardized marginal scores. "+common)
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.9))
    for i, (kind, ax) in enumerate(zip(("lk", "global"), axes)):
        lags = (5, 15, 30, 60)
        for c, style in (("u", "-"), ("v", "--")):
            key = "lk_mean_"+c if kind == "lk" else "global_"+c
            arrays = [[e["persistence"][key][str(l)]["correlation"] for e in events
                       if e["persistence"][key][str(l)]["correlation"] is not None] for l in lags]
            q = np.array([np.quantile(a, [.25, .5, .75]) for a in arrays])
            ax.plot(lags, q[:, 1], color="black", ls=style, label=c.upper())
            ax.fill_between(lags, q[:, 0], q[:, 2], color="0.7", alpha=.25)
        ax.set(xlabel="Nominal separation (minutes)", ylabel=f"{'LK' if kind == 'lk' else 'Global'} correlation",
               ylim=(-1, 1), xlim=(0, 65), xticks=lags)
        ax.text(.95, .06, f"({chr(97+i)})", transform=ax.transAxes, ha="right", va="bottom")
        ax.legend(frameon=False)
    save(fig, "e1_motion_persistence", "Observed motion-descriptor persistence. (a) Frame-mean LK "
         "components and (b) credible global translation components. Lines are event medians and "
         "shading spans event quartiles, separately for U (solid) and V (dashed). Each event/lag "
         "uses exactly timestamp-matched available pairs, with at least ten pairs and nonconstant "
         "components. Availability can differ by component/lag. No missing value is filled or "
         "compacted out of time. These are descriptive temporal correlations of estimates, not "
         "latent-motion persistence or independently identified LK error correlation. "+common)
    atomic_json(archive/"report.json", dict(distributions=distributions, monthly=monthly, figure_display=clipped,
                outputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
                report_source_sha256=sha256(Path(__file__).read_bytes()).hexdigest()))
    atomic_json(figures/"e1_characterisation_figures.json", dict(archive=str(archive),
                source_summary_sha256=sha256((archive/"summary.json").read_bytes()).hexdigest(),
                outputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files}))
    print(json.dumps(distributions, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--fig-dir", type=Path, default=Path(__file__).resolve().parents[1]/"figs")
    args = parser.parse_args()
    report(args.archive, args.fig_dir)
