"""Plot empirical quantiles of paired issue-time CSI in the frozen Sydney strata."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUN = Path.home() / "data/alan/psteps_advect_data/runs/paper/lk_observed_replay_v1"
GROUPS = {"slow": "Slow", "middle": "Median", "fast": "High"}


def main():
    issues = pd.read_csv(RUN / "per_issue_counts.csv")
    assert issues.issue_utc.is_unique
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.3), sharex=True, sharey=True,
                             layout="constrained")
    diff, panels = plt.subplots(2, 3, figsize=(11, 6.3), sharex=True, sharey=True,
                                layout="constrained")
    rows = []
    for col, (group, label) in enumerate(GROUPS.items()):
        subset = issues.loc[issues.stratum == group]
        for row, threshold in enumerate((1, 5)):
            ax, panel = axes[row, col], panels[row, col]
            scores = {}
            for method in ("ordinary", "selected"):
                counts = subset[[f"{method}_{threshold}_{stat}"
                                 for stat in ("hits", "misses", "false_alarms")]]
                union = counts.sum(axis=1)
                scores[method] = counts.iloc[:, 0].div(union.where(union > 0))
            paired = pd.DataFrame(scores).dropna()
            paired["difference"] = paired.selected - paired.ordinary
            for name, values in paired.items():
                record = dict(stratum=group, threshold_mm_h=threshold, series=name,
                              issues=len(subset), defined_pairs=len(values))
                for p in (0, 1, 5, 50, 95, 99, 100):
                    record[f"p{p}"] = values.quantile(p / 100)
                rows.append(record)
                target = panel if name == "difference" else ax
                target.plot(np.linspace(0, 100, len(values)), np.sort(values),
                            color="0.42" if name == "ordinary" else "black",
                            linestyle="--" if name == "ordinary" else "-",
                            linewidth=1.4, label=name.capitalize())
            panel.axhline(0, lw=0.8, color="0.55", zorder=0)
            for axis in (ax, panel):
                axis.grid(axis="y", alpha=0.2)
                axis.set_xticks([0, 25, 50, 75, 100])
                axis.set_title(f"{label} · {len(paired):,} issues")
            if col == 0:
                ax.set_ylabel(f"{threshold} mm/h\nCSI")
                panel.set_ylabel(f"{threshold} mm/h\nSelected − ordinary CSI")
    axes[0, 0].legend(frameon=False)
    # A linear central interval keeps near-zero differences readable.
    panels[0, 0].set_yscale("symlog", linthresh=0.005, linscale=1)
    ticks = [-0.1, -0.03, -0.01, -0.005, 0, 0.005, 0.01, 0.03, 0.1]
    lo, hi = panels[0, 0].get_ylim()
    ticks = [v for v in ticks if lo <= v <= hi]
    panels[0, 0].set_yticks(ticks, [f"{v:g}" for v in ticks])
    fig.supxlabel("Percentile of issue-time CSI")
    diff.supxlabel("Percentile of paired issue-time CSI difference")
    for graphic, name in ((fig, "csi"), (diff, "paired_difference")):
        graphic.savefig(ROOT / "figs" / f"sydney_replay_{name}_distributions.png", dpi=180)
        plt.close(graphic)
    pd.DataFrame(rows).to_csv(ROOT / "results/tables/sydney_replay_csi_quantiles.csv", index=False)


if __name__ == "__main__":
    main()
