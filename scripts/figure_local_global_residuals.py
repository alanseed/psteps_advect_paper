"""Render paper Figure 1 from the E1 per-time export."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t


def main():
    archive = Path.home() / "data/alan/psteps_advect_data/runs/paper/event_characterisation/syd_2025_characterisation_v1"
    data = pd.read_csv(archive / "per_time.csv", low_memory=False)
    output = Path(__file__).resolve().parents[1] / "figs/paper_figs"
    output.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.5), layout="constrained")
    residuals = []
    summaries = []
    for ax, component, label in zip(axes[0], "uv", ["(a)", "(b)"]):
        paired = data[[f"global_{component}", f"lk_mean_{component}"]].dropna()
        global_motion, local = paired.to_numpy().T
        residual = local - global_motion
        np.testing.assert_allclose(residual, data.loc[paired.index, f"mean_{component}_minus_global"], atol=1e-12)
        residuals.append(residual)
        low, high = np.quantile(paired, [.001, .999])
        pad = .05 * max(1, high - low)
        low, high = low - pad, high + pad
        inside = paired.ge(low).all(axis=1) & paired.le(high).all(axis=1)
        ax.hexbin(global_motion[inside], local[inside], gridsize=45, mincnt=1, bins="log", cmap="Greys")
        ax.plot([low, high], [low, high], color="0.5", ls="--", lw=.8)
        ax.set(xlabel=f"Global {component.upper()} (m/s)", ylabel=f"Mean LK {component.upper()} (m/s)",
               xlim=(low, high), ylim=(low, high), aspect="equal")
        ax.text(.03, .96, label, transform=ax.transAxes, va="top")

        quartiles = pd.qcut(np.abs(global_motion), 4)
        grouped = pd.Series(residual).groupby(quartiles, observed=True)
        summaries.append((grouped.median(), grouped.std()))

    edges = np.arange(-12.25, 12.51, .5)
    midpoints = (edges[:-1] + edges[1:]) / 2
    x = np.linspace(-12, 12, 801)
    for ax, residual, component, label in zip(axes[1], residuals, "UV", ["(c)", "(d)"]):
        df, location, scale = t.fit(residual)
        counts, _ = np.histogram(residual, edges)
        occupied = counts > 0
        ax.scatter(midpoints[occupied], counts[occupied] / (.5 * residual.size),
                   s=11, color=".45", zorder=3)
        ax.plot(x, t.pdf(x, df, loc=location, scale=scale), color="black", lw=1.2)
        ax.set(xlabel=f"Mean LK − global {component} (m/s)", ylabel="Probability density (s/m)",
               yscale="log", ylim=(1e-5, 1), xlim=(-12.3, 12.3), box_aspect=1)
        ax.text(.03, .96, label, transform=ax.transAxes, va="top")
        ax.text(.5, .04, f"Student’s t    ν = {df:.2f}\nLocation {location:+.2f} m/s    Scale {scale:.2f} m/s",
                transform=ax.transAxes, ha="center", fontsize=8,
                bbox=dict(facecolor="white", edgecolor=".75", pad=3))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(output / f"figure_1_local_global_motion.{ext}", dpi=400)
    plt.close(fig)
    caption = (
        "Figure 1. Baseline comparison of local and global apparent rainfall motion for the 107 qualifying Sydney storms in 2025. "
        "Panels (a) and (b) compare the whole-image translation with the mean of accepted Lucas–Kanade (LK) "
        f"feature velocities for U and V, respectively. Each component has {len(residuals[0]):,} valid-time pairs "
        "with a credible global estimate and an available LK mean. Darker hexagons indicate higher counts "
        "on a logarithmic scale. Dashed lines mark equality. Scatter axes span the pooled 0.1st to 99.9th "
        "percentiles for each component with 5% padding. Across quartiles of absolute global component "
        f"magnitude, median differences are within {np.ceil(max(v.abs().max() for v, _ in summaries)*100)/100:.2f} m/s "
        "of zero for both components. Sample standard deviations are largest in the upper quartile "
        f"({summaries[0][1].iloc[-1]:.2f} m/s for U and {summaries[1][1].iloc[-1]:.2f} m/s for V). "
        "Panels (c) and (d) show the signed differences (mean LK minus global) for U and V on a "
        "logarithmic density axis. Points show occupied 0.5 m/s bins centred from −12 to 12 m/s. "
        "Solid curves show Student’s t densities fitted by maximum likelihood. Density normalization "
        "and fitting use the full sample for each component. "
        "The fitted tails describe differences between the two baseline estimates before applying the methods developed later in the paper to detect large LK errors."
    )
    (output / "figure_1_local_global_motion_caption.txt").write_text(caption)


if __name__ == "__main__":
    main()
