"""Plot one observed storm selected by proximity to both five-minute component medians."""
from pathlib import Path

from bson import ObjectId
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pysteps_param import get_db

ROOT = Path(__file__).resolve().parents[1]
STEM = ROOT / "figs/paper_figs/forward_eulerian_five_minute_median_storm"


def main():
    data = pd.read_csv(ROOT / "results/forward_eulerian_v1/per_storm.csv")
    wet = data.loc[data.population == "endpoints"]
    components = ["gamma_u", "gamma_v"]
    five = wet.loc[wet.lag_minutes == 5].set_index("storm")[components].sort_index()
    assert len(five) == 107 and five.index.is_unique and np.isfinite(five).all().all()
    medians = five.median()
    storm = ((five / medians - 1).pow(2).sum(axis=1)).idxmin()
    event = get_db(target_db="BOM").storms.find_one({"_id": ObjectId(storm)}, {"start": 1, "end": 1})
    label = event["start"].strftime("%d %B %Y")
    case = wet.loc[wet.storm == storm].set_index("lag_minutes").sort_index()
    table = case[["storm", "time_pairs", "wet_cell_pairs", *components]].copy()
    assert list(table.index) == list(range(5, 61, 5))
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.3, 3.45), layout="constrained")
    for ax, key, panel in zip(axes, components, ["(a) Eastward, $U$", "(b) Northward, $V$"]):
        groups = wet.groupby("lag_minutes")[key]
        assert (groups.count() == 107).all()
        q = groups.quantile([.25, .5, .75]).unstack()
        for level, name in [(.25, "q25"), (.5, "median"), (.75, "q75")]:
            table[key+"_"+name] = q[level]
        ax.fill_between(q.index, q[.25], q[.75], color="0.87", label="Middle 50% of storms")
        ax.plot(q.index, q[.5], "--", color="0.36", lw=1.4, label="Storm median")
        ax.plot(case.index, case[key], "-o", color="0.10", lw=1.5, ms=3.4, label=label)
        ax.set(xlabel="Time lag (min)", xticks=[5,15,30,45,60], ylim=(0,None))
        ax.set_title(panel, loc="left", fontsize=10)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", color="0.9", lw=.55)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Semivariance (m² s⁻²)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    for ext in [".pdf", ".png"]:
        fig.savefig(STEM.with_suffix(ext), dpi=320)
    plt.close(fig)
    table.to_csv(STEM.with_name(STEM.name+"_curves.csv"))
    caption = (
        f"Eulerian temporal semivariograms of the eastward and northward components of forward "
        f"Lucas–Kanade velocity for the Sydney storm of {label} "
        f"({event['start']:%H:%M}–{event['end']:%H:%M} UTC). Solid lines with dots show the selected storm. "
        "Dashed lines and shading give the pointwise median and interquartile range across 107 storms. "
        "The storm was selected using only the five-minute lag, by minimising the sum of squared "
        "fractional departures from the respective U and V storm medians. Each semivariance is half "
        "the mean squared change in the dense forward analysis at fixed grid cells with observed "
        "rainfall above 1 mm h⁻¹ at both track-origin times and valid radar coverage in both input "
        "images of each analysis. Eligible time pairs receive equal weight within each storm.\n")
    STEM.with_name(STEM.name+"_caption.txt").write_text(caption)
    print(table.loc[[5,60]].to_string())


if __name__ == "__main__":
    main()
