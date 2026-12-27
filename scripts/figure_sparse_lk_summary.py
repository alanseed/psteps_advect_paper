"""Render Sydney sparse LK diagnostics from the two archived analyses."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

from psteps_advect.spatial_structure import EDGES, bin_predictions, fit_model, model_gamma


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "figs/paper_figs/sparse_lk_summary"


def main(runs):
    density = json.loads((ROOT / "figs/lk_marginal_density.json").read_text())
    spatial = runs / "lk_variograms/spatial_structure_v1"
    summary = json.loads((spatial / "summary.json").read_text())
    for key in ("source_run", "source_manifest_sha256", "source_pair_inventory_sha256"):
        assert density["source_settings"][key] == summary["metadata"][key]
    np.testing.assert_array_equal(EDGES, summary["metadata"]["edges_km"])
    curves = summary["curves"]["standardised"]
    empirical = np.array(curves["estimate"], float)[0, :, 0]
    interval = np.array(curves["ci95"], float)[:, 0, :, 0]
    with np.load(spatial / "field_statistics.npz") as fields:
        weights = fields["distance_weights"][0, :, 0].sum(axis=1)
    # For identical geometry, fitting the component mean minimises the joint
    # equal-component sum of squares up to an additive constant.
    np.testing.assert_array_equal(weights[0], weights[1])
    fit = fit_model(empirical.mean(axis=0), weights[0])
    assert fit["status"] == "ok"
    parameters = fit["parameters"]
    mask = (EDGES[:-1] >= 5) & (EDGES[1:] <= 100)
    prediction = bin_predictions(parameters, weights[0])
    print("Shared parameters", parameters)
    print("Shared RMSE", np.sqrt(np.mean((empirical[:, mask] - prediction[mask])**2, axis=1)))
    fields = pd.read_csv(runs / "lk_marginals/normal_marginals_v1/per_field.csv", low_memory=False)
    accepted = fields[(fields.population == "accepted") & fields.excluded_reason.isna()]
    print(accepted.groupby("component").agg(times=("n", "size"), vectors=("n", "sum"),
          skewness=("skewness", "mean"), excess_kurtosis=("excess_kurtosis", "mean")))

    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "svg.fonttype": "none"})
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 5.0), sharey="row", layout="constrained")
    lag = (EDGES[1:] + EDGES[:-1]) / 2
    h = np.linspace(5, 100, 400)
    z = np.linspace(-4, 4, 401)
    for i, component in enumerate(("U", "V")):
        top, bottom = axes[:, i]
        top.set_title(f"({chr(97+i)})  {component}", loc="left")
        bottom.set_title(f"({chr(99+i)})  {component}", loc="left")
        distribution = density["results"]["accepted"][component]
        edges = np.array(distribution["edges"])
        y = np.array(distribution["density"])
        np.testing.assert_allclose(np.dot(np.diff(edges), y), 1)
        lo, hi = np.array(distribution["ci95"])
        top.fill_between(edges, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post",
                         color=".78", linewidth=0)
        top.stairs(y, edges, baseline=None, color=".12", linewidth=1.15, label="Accepted tracks")
        top.plot(z, norm.pdf(z), "--", color=".34", linewidth=1.2, label="Standard Normal")
        top.set(xlim=(-4, 4), ylim=(0, .52), xlabel=f"Standardised velocity, $z_{component}$")
        supported = np.isfinite(empirical[i])
        bottom.fill_between(lag[supported], *interval[:, i][:, supported], color=".78", linewidth=0)
        bottom.plot(lag[supported], empirical[i, supported], "o", color=".15", ms=3.4,
                    label="Empirical")
        bottom.plot(h, model_gamma(h, parameters), color=".15", lw=1.2, label="Shared Matérn")
        bottom.set(xlim=(0, 125), ylim=(0, None), xticks=np.arange(0, 126, 25),
                   xlabel="Separation (km)")
    axes[0, 0].set_ylabel("Probability density")
    axes[1, 0].set_ylabel("Standardised semivariance")
    axes[0, 0].legend(frameon=False, loc="upper right", fontsize=8)
    axes[1, 0].legend(frameon=False, loc="upper left", fontsize=8)
    for extension in ("pdf", "png", "svg"):
        fig.savefig(OUTPUT.with_suffix("." + extension), dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=Path.home() / "data/alan/psteps_advect_data/runs")
    main(parser.parse_args().runs)
