"""Compare signed E1 component residual models using full fits and held-out storms."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


def main():
    archive = Path.home() / "data/alan/psteps_advect_data/runs/paper/event_characterisation/syd_2025_characterisation_v1"
    data = pd.read_csv(archive / "per_time.csv", low_memory=False)
    data = data.dropna(subset=["mean_u_minus_global", "mean_v_minus_global"])
    folds = np.array_split(np.random.default_rng(42).permutation(data.storm_id.unique()), 5)
    output = Path(__file__).resolve().parents[1] / "figs/paper_figs"
    output.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.45), sharey=True, layout="constrained")
    edges = np.arange(-12.25, 12.51, .5)
    x = np.linspace(-12, 12, 1001)
    for c, panel, ax in zip("uv", "ab", axes):
        r = data[f"mean_{c}_minus_global"].to_numpy()
        counts, _ = np.histogram(r, edges)
        keep = counts > 0
        ax.scatter(((edges[1:] + edges[:-1]) / 2)[keep], counts[keep] / (.5 * len(r)),
                   s=12, color=".45", label="Observed", zorder=3)
        print(c, "observed beyond 10 m/s", sum(abs(r) > 10))
        for model, label, style in [(stats.laplace, "Laplace", "--"), (stats.t, "Student’s t", "-")]:
            fit = model.fit(r)
            ax.plot(x, model.pdf(x, *fit), style, color="black", lw=1.15, label=label)
            expected = 0.
            score = 0.
            for fold in folds:
                test = data.storm_id.isin(fold).to_numpy()
                params = model.fit(r[~test])
                expected += test.sum() * (model.cdf(-10, *params) + model.sf(10, *params))
                score += model.logpdf(r[test], *params).sum()
            print(label, fit, "held-out expected", expected, "mean log density", score / len(r))
        ax.set(yscale="log", ylim=(1e-5, 1), xlim=(-12.3, 12.3),
               xlabel="Mean LK − global (m/s)", title=f"({panel}) {c.upper()} component")
    axes[0].set_ylabel("Probability density (s/m)")
    axes[1].legend(frameon=False, loc="lower center")
    for ext in ("png", "svg", "pdf"):
        fig.savefig(output / f"component_residual_models.{ext}", dpi=400)
    plt.close(fig)
    (output / "component_residual_models_caption.txt").write_text(
        f"Distributions of signed differences between mean local Lucas–Kanade (LK) feature velocity and "
        f"global whole-image translation for the (a) U and (b) V components across {data.storm_id.nunique()} "
        f"qualifying Sydney storms in 2025. Points show empirical density in occupied 0.5 m/s bins "
        f"centred from −12 to 12 m/s on a logarithmic density axis. Densities are normalized using "
        f"all {len(data):,} valid times per component. Dashed and solid curves are Laplace and Student’s t "
        f"densities, respectively, fitted by maximum likelihood separately to each full component sample."
    )


if __name__ == "__main__":
    main()
