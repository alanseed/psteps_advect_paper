"""Plot the archived Stage 1 held-out curves for the paper."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

FIGS = Path(__file__).resolve().parents[1] / "figs" / "paper_figs"
STEM = "latent_matern_semivariograms"


def main():
    curves = pd.read_csv(FIGS / f"{STEM}_curves.csv")
    observations = curves.pivot(index="h_km", columns="component", values="observed")
    model = curves.pivot(index="h_km", columns="component", values="selected")
    pd.testing.assert_series_equal(model.U, model.V, check_names=False)
    fig, ax = plt.subplots(figsize=(5.9, 3.65), layout="constrained")
    ax.axvspan(30, 100, color="0.94", zorder=0)
    ax.set_axisbelow(True)
    ax.grid(True, which="major", axis="both", color="0.78", linewidth=0.55, linestyle=":")
    ax.plot(model.index, model.U, color="0.25", lw=1.6, label="Matérn model after LK response")
    for component, marker, face in [("U", "o", "black"), ("V", "^", "white")]:
        ax.plot(observations.index, observations[component], ls="none", marker=marker,
                color="black", mfc=face, ms=4.8, label=f"Observed {component}")
    ax.set(xlabel="Separation (km)", ylabel="Standardised semivariance",
           xlim=(0, 125), ylim=(0, 1.4), xticks=range(0, 126, 25))
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.spines[["right", "top"]].set_visible(False)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{STEM}.{ext}", dpi=350)
    plt.close(fig)


if __name__ == "__main__":
    main()
