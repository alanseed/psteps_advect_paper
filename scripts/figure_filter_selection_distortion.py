"""Render the paper figure from the frozen E2 and Stage A archives."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from psteps_advect.filter_distortion import EDGES, FILTERS


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = Path.home() / "data/alan/psteps_advect_data/runs/paper/lk_response"
MODEL = ARCHIVE / "e2_centred_main_v1/analysis/development_model.json"
MEASUREMENTS = ARCHIVE / "filter_distortion_v2/measurements.npz"
JOINT = ARCHIVE / "joint_response_v2"
OUTPUT = ROOT / "figs/filter_selection_distortion"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    model = json.loads(MODEL.read_text())
    candidates = model["candidates"]
    widths = np.array([4, 6, 8, 10, 12])
    scores = {}
    for unit in (True, False):
        rows = [r for r in candidates if r["loss"] == "ordinary" and r["unit_gain"] == unit]
        scores[unit] = [next(r["cv_mse"] for r in rows if r["width"] == w) for w in widths]
    with np.load(MEASUREMENTS) as data:
        pick = data["beta"] == 2.7
        hi = FILTERS.index(("gaussian", 8.0))
        variance = data["moments"][pick, hi, 0, :, 0]
        curves = data["variograms"][pick, hi, 0] / variance[:, None, :, None]
        curves = curves.mean(axis=2)
        median = np.median(curves, axis=0)
        retained = np.median(np.mean(data["moments"][pick, hi, 0, :, 1] / variance, axis=1))
        mse = np.median(np.mean(data["moments"][pick, hi, 0, :, 3] / variance, axis=1))
        assert len(variance) == 64 and np.isclose(retained, 0.6776, atol=0.0001)
        assert np.isclose(mse, 0.1623, atol=0.0001)

    freeze = json.loads((JOINT / "model_freeze.json").read_text())
    mi = next(i for i, m in enumerate(freeze["models"]) if m["name"] == "gaussian_ordinary_8")
    with np.load(JOINT / "bank.npz") as bank, np.load(JOINT / "evaluation.npz") as evaluation:
        pick = (bank["beta"] == 2.7) & (bank["cohort"] == 1) & (bank["support"] >= 20)
        values = evaluation["gamma"][mi, pick, :3] / bank["variances"][pick, None, :, None]
        # Preserve missing bins, and combine the two components before the field median.
        matched = np.nanmedian(np.mean(values, axis=2), axis=0)
        counts = np.isfinite(values[:, 0, 0]).sum(axis=0)
        n_fields = int(pick.sum())

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(10.8, 3.3), layout="constrained")
    ax.plot(widths, scores[True], "o-", color="black", label="Unit gain")
    ax.plot(widths, scores[False], "s--", color="0.5", label="Fitted gain")
    ax.axvline(8, color="0.75", lw=1, zorder=0)
    ax.set(xlabel="Gaussian standard deviation (km)", ylabel="LK prediction MSE ((m/s)²)",
           xticks=widths, title="(a) Response selection")
    ax.legend(frameon=False, loc="upper right")
    h = (EDGES[:-1] + EDGES[1:]) / 2
    for series, label, style in zip(median, ("Truth", "Filtered truth", "Difference"), ("-", "--", ":")):
        bx.plot(h, series, style, color="black", lw=1.6, label=label)
    bx.set(xscale="log", yscale="log", xlim=(5, 100), xlabel="Separation (km)",
           ylabel="Semivariance / truth variance", title=r"(b) Distortion, $\beta=2.7$")
    bx.legend(frameon=False, loc="lower right")
    for series, label, style in zip(matched, ("Truth", "LK estimates", "Filtered truth"), ("-", "-.", "--")):
        cx.plot(h, series, style, color="black", lw=1.6, label=label)
    cx.set(xscale="log", yscale="log", xlim=(5, 100), xlabel="Separation (km)",
           ylabel="Semivariance / truth variance", title="(c) Matched LK locations")
    cx.legend(frameon=False, loc="lower right", fontsize=8)
    for ext in ("pdf", "png"):
        fig.savefig(OUTPUT.with_suffix("." + ext), dpi=400)
    plt.close(fig)
    caption = ("Gaussian response selection and its effect on a synthetic motion field. "
        "(a) Four-fold development cross-validation mean squared error between accepted sparse LK vectors and "
        "filtered interval truth on common support, for unit gain and fitted non-DC gain. "
        "The selection used three rainfall environments, beta 2.3, 2.7 and 3.1, and two motion amplitudes; "
        "8 km with fitted gain 0.9834 was selected. (b) Full-grid isotropic semivariograms of truth, "
        "Gaussian sigma-8 filtered truth, and filtered-minus-truth difference for beta=2.7, a plausible "
        "example of latent motion structure. Lines are medians of 64 independent blocks after dividing each "
        "component by its own truth variance and averaging U and V within each block. The median retained "
        "variance is 0.678 and distortion MSE is 0.162 of truth variance. Filtering is periodic and does not "
        "renormalize variance; semivariograms use ordinary non-wrapping grid pairs. Panel (b) is a separate "
        "known-filter experiment in one rainfall environment and does not use LK velocities. Independently "
        "aggregated medians do not obey an additive variogram identity. The results support a working "
        "response under tested advection-only conditions rather than unique identification of a kernel. "
        "(c) Semivariograms of truth, LK vectors and Gaussian sigma-8 filtered truth at the same accepted "
        "LK locations, for the beta=2.7 held-out cohort of the same Stage A synthetic cases. "
        "The Gaussian has its Stage B fitted non-DC gain; curves are per-bin medians after component "
        "normalization and averaging, with at least 20 vectors per field and 30 pairs per bin. "
        "The held-out cohort was previously used for engineering and its variogram support falls below "
        "the 24-of-32 gate in some bins; these comparisons are descriptive. Support changes with separation, "
        "and rare large LK errors can have more influence on means than the medians shown here.")
    OUTPUT.with_name(OUTPUT.name + "_caption.txt").write_text(caption + "\n")
    provenance = {"e2_model": str(MODEL), "e2_model_sha256": sha256(MODEL),
                  "stage_a_measurements": str(MEASUREMENTS), "stage_a_measurements_sha256": sha256(MEASUREMENTS),
                  "figure_script_sha256": sha256(Path(__file__)), "beta": 2.7,
                  "joint_bank_sha256": sha256(JOINT / "bank.npz"),
                  "joint_evaluation_sha256": sha256(JOINT / "evaluation.npz"),
                  "joint_model_freeze_sha256": sha256(JOINT / "model_freeze.json"),
                  "matched_eligible_fields": n_fields, "matched_bin_field_counts": counts.tolist(),
                  "gaussian_sigma_km": 8, "independent_stage_a_blocks": len(variance),
                  "retained_variance_median": retained, "distortion_mse_median": mse}
    OUTPUT.with_name(OUTPUT.name + "_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    main()
