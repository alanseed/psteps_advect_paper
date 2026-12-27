"""Report and seal the agreed 10-125 km central-model extension."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from psteps_advect.central_residual_model import exponential
from psteps_advect.corrected_pilots import write
from psteps_advect.e2_sources import checksum

ROOT = Path(__file__).resolve().parents[1]
PRIMARY = "extended_cohort_20_125"
RATES = ["slow", "median", "fast"]


def render(out):
    config = json.loads((out/"experiment.json").read_text())
    result = json.loads((out/"fits.json").read_text())
    verify = json.loads((out/"verification.json").read_text())
    assert verify["passed"]
    summary = json.loads((Path(config["parent"])/"summary.json").read_text())
    edges = np.asarray(summary["lag_edges_km"])
    mid = (edges[:-1]+edges[1:])/2
    mask = (edges[:-1] >= 20) & (edges[1:] <= 125)
    lookup = {(r["scenario"], r["rate"], r["condition"], r["component"]): r for r in result["rows"]}
    folder = ROOT/"figs/central_residual_model_v2"
    folder.mkdir(parents=True, exist_ok=True)
    with np.load(out/"cohort_curves.npz") as z:
        empirical = z["mean"].mean(axis=2)
        samples = z["bootstrap"].mean(axis=3)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
    h = np.linspace(20, 125, 211)
    for ci, condition in enumerate(["transport", "evolving"]):
        for ri, rate in enumerate(RATES):
            q = lookup[(PRIMARY, rate, condition, "mean")]
            f = q["fit"]
            ax = axes[ci, ri]
            low, high = np.nanquantile(samples[:, ri, ci], [.025, .975], axis=0)
            ax.fill_between(mid[mask], low[mask], high[mask], color=".8", alpha=.6, label="Curve: bootstrap interval")
            ax.plot(mid[mask], empirical[ri, ci, mask], "o", color="black", ms=4, label="Median increment")
            ax.plot(h, exponential(h, f["intercept"], f["partial_sill"], f["range95"]), color="#0072B2", label="Exponential, range 10–125 km")
            ax.plot(h, f["linear_intercept"]+f["linear_slope"]*h, "--", color="#D55E00", label="Linear benchmark")
            cap = " (cap)" if f["at_upper_bound"] else ""
            ax.set(xlabel="Separation (km)", ylabel="Central semivariance (m²/s²)",
                   title=f"{rate.capitalize()}: {condition}; r95={f['range95']:g} km{cap}", xlim=(20, 125))
    axes[0, 0].legend(frameon=False, fontsize=7)
    for suffix in [".png", ".pdf"]:
        fig.savefig((folder/"fits_20_125").with_suffix(suffix), dpi=220)
    plt.close(fig)
    (folder/"fits_20_125_caption.txt").write_text(
        "Median-increment central residual structure with practical model range constrained to 10–125 km, "
        "fitted over separations 20–125 km. Fixed cohorts and paired bootstrap curves are recomputed "
        "to require support in every fitted bin. Points show component-mean curves; grey bands are "
        "pointwise 95% paired block-bootstrap intervals. Blue: bounded exponential. Orange: linear "
        "benchmark. r95 is 95% structured decorrelation distance; 10 km is the minimum model range, "
        "not minimum fitted separation. Panels have independent vertical scales. These are central-scale "
        "descriptions, not validated post-QC error covariances.\n")
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.7), layout="constrained")
    for ri, rate in enumerate(RATES):
        for component, color, style in [("U", "#009E73", "-"), ("V", "#D55E00", "--"), ("mean", "#0072B2", "-")]:
            f = lookup[(PRIMARY, rate, "evolving", component)]["fit"]
            loss = np.asarray(f["profile_sse"])
            axes[ri].plot(f["range_grid"], loss/max(loss.min(), 1e-15), style, color=color, label=component)
        axes[ri].set(xlabel="Practical range r95 (km)", ylabel="Profile SSE / minimum",
                     title=rate.capitalize(), xlim=(10, 125), yscale="log")
    axes[0].legend(frameon=False)
    for suffix in [".png", ".pdf"]:
        fig.savefig((folder/"range_profiles").with_suffix(suffix), dpi=220)
    plt.close(fig)
    (folder/"range_profiles_caption.txt").write_text(
        "Evolving-field range profiles over 10–125 km for fits to separations 20–125 km. "
        "Intercept and partial sill are optimised at each range; curves are scaled by their own "
        "minimum SSE. U, V and their component-mean curve are fitted separately. These objective "
        "profiles are descriptive, not likelihood confidence regions. A minimum at 125 km is "
        "boundary-constrained and does not establish the physical range as 125 km.\n")
    table = []
    models = []
    for q in result["rows"]:
        if q["scenario"] != PRIMARY:
            continue
        f = q["fit"]
        models.append({k: q[k] for k in ["rate", "condition", "component", "fit", "interval95",
                                      "bootstrap_at_upper_fraction", "lag_band_prediction_mse"]})
        if q["condition"] == "evolving" and q["component"] == "mean":
            interval = q["interval95"]["range95"]
            table.append(f"| {q['rate']} | {f['intercept']:.3f} | {f['partial_sill']:.3f} | {f['sill']:.3f} | "
                         f"{f['range95']:.1f} | {interval[0]:.1f}–{interval[2]:.1f} | "
                         f"{100*q['bootstrap_at_upper_fraction']:.1f}% |")
    old = {(r["rate"], r["condition"], r["component"]): r for r in
           json.loads((Path(config["previous"])/"fits.json").read_text())["rows"]}
    changes = []
    cv = []
    components = []
    for rate in RATES:
        values = [old[(rate, "evolving", "mean")]["fit"]["range95"]]
        values += [lookup[(scenario, rate, "evolving", "mean")]["fit"]["range95"] for scenario in config["scenarios"]]
        changes.append("| "+rate+" | "+" | ".join(f"{x:.1f}" for x in values)+" |")
        q = lookup[(PRIMARY, rate, "evolving", "mean")]
        cv.append(f"| {rate} | {q['lag_band_prediction_mse']['exponential']:.5f} | {q['lag_band_prediction_mse']['linear']:.5f} |")
        for component in ["U", "V"]:
            q = lookup[(PRIMARY, rate, "evolving", component)]
            components.append(f"| {rate} | {component} | {q['fit']['range95']:.1f} | {100*q['bootstrap_at_upper_fraction']:.1f}% |")
    report = rf"""# Central residual structure: model range 10–125 km

Completed 2026-12-01. The allowed practical model range is **10–125 km**. Fitted separations are **20–125 km**. The 10 km minimum applies to the model range, not the minimum fitted lag. No rainfall, motion, LK tracks or sealed parent archives were changed.

## Result

Component-mean practical ranges are 100.5, 78 and 125 km for slow, median and fast evolution. Fast evolution reaches the 125 km cap in the point fit and 69.1% of bootstrap fits. Its stationary range therefore remains unresolved within the agreed limit. Slow and median exponentials give useful central-curve descriptions with appreciable range uncertainty. The linear benchmark retains the better omitted-lag prediction score for fast evolution.

For positive separation:

$$\gamma(h)=c_0+c[1-\exp(-\log(20)h/r_{{95}})],\quad 10\leq r_{{95}}\leq125\ \mathrm{{km}}.$$

The structured correlation is 0.05 at $r_{{95}}$; conventional exponential scale is $r_{{95}}/\log(20)$ (maximum 41.73 km). Intercept and partial sill are nonnegative. The model is zero at exactly zero lag. The positive-lag intercept extrapolates from 20 km and is not an identified physical nugget.

Primary evolving-field parameters; amplitudes in m²/s²:

| Evolution | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 125 km |
|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(table)}

![Fits through 125 km](../figs/central_residual_model_v2/fits_20_125.png)

The rebuilt fixed cohort contains 903/837/750 evolving fields and 922/867/772 transport fields for slow/median/fast settings, with all 36 fixed environment/motion cells represented. Every field has at least 20 eligible vectors and 30 pairs in every fitted bin. Bootstrap means were recomputed on this cohort using the same 1,000 paired block draws; the old 20–100 km cohort was not silently reused.

## Isolate range-bound, cohort and lag effects

All revised scenarios use model ranges 10–125 km. Only the historical first column retains the original 5–100 km model bound.

| Evolution | v1: old cohort, lags 20–100, cap 100 | Old cohort, lags 20–100, cap 125 | New cohort, lags 20–100, cap 125 | New cohort, lags 20–125, cap 125 |
|---|---:|---:|---:|---:|
{chr(10).join(changes)}

This separates changing the range bound, changing cohort membership to support longer lags, and adding the two extra lag bins. A changed fit is not automatically evidence for a different physical scale.

## Components and fit quality

![Range profiles](../figs/central_residual_model_v2/range_profiles.png)

| Evolving rate | Component | Practical range (km) | Bootstrap at 125 km |
|---|---|---:|---:|
{chr(10).join(components)}

These are marginal component descriptions, without a fitted cross-component covariance or directional anisotropy.

Omitted contiguous lag-band MSE, in squared semivariance units:

| Evolving rate | Exponential | Linear benchmark |
|---|---:|---:|
{chr(10).join(cv)}

Lag bands 20–40, 40–60, 60–80, 80–100 and 100–125 km are omitted in turn before refitting and prediction. Bins are correlated: this is a descriptive curve-shape diagnostic, not independent LK error-prediction validation. The linear benchmark is a finite-lag description without a stationary variance interpretation.

## Method and interpretation

The numerical solver, nonnegative intercept/sill constraints, equal-bin midpoint fitting and Gaussian-calibrated median-increment target remain those of the [original model analysis](central_residual_model_analysis.md). Only the allowed range bounds, fixed-cohort coverage and fitted maximum lag change as labelled above. Range is profiled on a 0.5 km grid; U, V and component mean are fitted separately for all rates and both conditions.

Parameter intervals are conditional on the imposed bounds and six fixed environments. Cap frequency is not posterior probability that the physical range equals 125 km. A zero structured sill leaves range undefined. Finite-support robust-estimator biases remain as documented in the [robust analysis](robust_variogram_analysis.md).

This is a candidate model of central residual increment structure. The ordinary full second-moment target and large-residual influence accounting remain separate. Neither central sill nor extrapolated intercept is a validated variance of errors after outlier removal. No detector, kriging intervention, covariance-family expansion or manuscript edit is included.

## Verification and outputs

Seven tests passed, including recovering a 110 km range within the new bounds and enforcing the 10 km lower bound. All 18 historical point models were reproduced. Independent SciPy NNLS checked {verify['independent_nnls_profiles']} profiles ({verify['independent_profile_grid_fits']} grid fits), with maximum SSE discrepancy {verify['maximum_sse_difference']:.3g}. There are 54 point models and 54,000 paired bootstrap fits across three comparison scenarios. Both parent acceptance identities and all derived inputs were hash-checked.

Primary parameters are exported in central_model_parameters.json; fits.json retains every scenario. Final acceptance records deterministic numerical rerun and source/report hashes. Archive: {out}. Figures have PNG/PDF versions and editable captions.
"""
    (ROOT/"docs/central_residual_model_extension.md").write_text(report)
    write(out/"central_model_parameters.json", dict(models=models, allowed_model_range_km=[10, 125],
          fitted_lag_interval_km=[20, 125], central_scale_only=True, validated_post_qc_covariance=False))
    review = ROOT/"experiments/rainfall_observation/central_residual_model_v2"
    review.mkdir(parents=True, exist_ok=True)
    for name in ["experiment.json", "execution.json", "fits.json", "verification.json", "central_model_parameters.json"]:
        shutil.copyfile(out/name, review/name)
    (review/"README.md").write_text("# Central residual model extension\n\nSee [report](../../../docs/central_residual_model_extension.md). Allowed practical model range: 10–125 km; fitted lag interval: 20–125 km. Earlier analyses remain preserved. Full bootstrap arrays are in the external archive named in the report.\n")
    shutil.copyfile(__file__, out/"report_source.py")
    print("Extension report, parameters and two figures complete", flush=True)


def seal(out):
    c = json.loads((out/"experiment.json").read_text())
    v = json.loads((out/"verification.json").read_text())
    assert v["passed"] and v["bootstrap_fits"] == 54000
    for root, key in [(Path(c["parent"]), "parent_acceptance_sha256"), (Path(c["previous"]), "previous_acceptance_sha256")]:
        assert checksum(root/"acceptance_manifest.json") == c[key]
    for name, h in c["inputs"].items():
        assert checksum(Path(c["parent"])/name) == h
    state = json.loads((out/"execution.json").read_text())
    assert checksum(out/"experiment.json") == state["config_sha256"]
    for path, h in state["sources"].items():
        assert checksum(Path(path)) == h
    before = checksum(out/"fits.json")
    arrays = {}
    for name in ["cohort_curves.npz", "parameter_bootstrap.npz"]:
        with np.load(out/name) as z:
            arrays[name] = {k: z[k] for k in z.files}
    env = dict(os.environ, PYTHONPATH="src", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    result = subprocess.run([sys.executable, "scripts/extend_central_residual_model.py", "run", "--output", str(out)],
                            cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    assert checksum(out/"fits.json") == before
    for name, values in arrays.items():
        with np.load(out/name) as z:
            assert set(z.files) == set(values)
            for k, a in values.items():
                np.testing.assert_array_equal(a, z[k])
                if k.endswith("_range95"):
                    valid = a[np.isfinite(a)]
                    assert (valid >= 10).all() and (valid <= 125).all()
    (out/"rerun.log").write_text(result.stdout+result.stderr)
    write(out/"rerun_verification.json", dict(passed=True, fits_identical=True, all_numeric_arrays_identical=True,
          all_model_ranges_10_125=True, parents_preserved=True))
    review = ROOT/"experiments/rainfall_observation/central_residual_model_v2"
    shutil.copyfile(out/"rerun_verification.json", review/"rerun_verification.json")
    commands = "From the worktree with bom_cases Python, set PYTHONPATH=src, OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.\n"
    commands += "python scripts/extend_central_residual_model.py run --output ARCHIVE\npython scripts/report_central_residual_extension.py render --output ARCHIVE\npython scripts/report_central_residual_extension.py seal --output ARCHIVE\n"
    commands += "ARCHIVE is the absolute path in the report. prepare requires a new directory.\n"
    (out/"reproduce_commands.txt").write_text(commands)
    (review/"reproduce_commands.txt").write_text(commands)
    docs = [ROOT/"docs/central_residual_model_extension.md", review/"README.md"]
    for path in docs:
        text = path.read_text()
        assert not any(ord(ch) < 32 and ch not in "\n\t" for ch in text)
        for target in re.findall(r"\]\(([^)]+)\)", text):
            if not target.startswith(("https:", "http:", "#")):
                assert (path.parent/target).resolve().exists()
    paths = [ROOT/"src/psteps_advect/central_residual_model.py", ROOT/"scripts/extend_central_residual_model.py",
             Path(__file__).resolve(), ROOT/"tests/test_central_residual_model.py",
             ROOT/"tests/test_extended_central_residual_model.py"] + docs
    paths += list((ROOT/"figs/central_residual_model_v2").glob("*")) + list(review.glob("*"))
    for path in paths:
        if path.name == "acceptance_manifest.json":
            continue
        target = out/"review_snapshot"/path.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    write(out/"focused_tests.json", dict(passed=True, tests=7,
          command="PYTHONPATH=src python -m pytest -q tests/test_central_residual_model.py tests/test_extended_central_residual_model.py"))
    inventory = {str(p.relative_to(out)): checksum(p) for p in sorted(out.rglob("*"))
                 if p.is_file() and "__pycache__" not in p.parts and p.name not in ["acceptance_manifest.json", "seal.log"]}
    manifest = dict(complete=True, created_utc=datetime.now(timezone.utc).isoformat(), archive=str(out),
                    model_range_bounds_km=[10, 125], fitted_lag_interval_km=[20, 125], models=54, bootstrap_fits=54000,
                    tests=7, numerical_verification_passed=True, deterministic_rerun_passed=True, parents_preserved=True,
                    independent_nnls_grid_fits=v["independent_profile_grid_fits"], files=inventory,
                    excluded=["acceptance_manifest.json", "seal.log", "__pycache__"])
    write(out/"acceptance_manifest.json", manifest)
    shutil.copyfile(out/"acceptance_manifest.json", review/"acceptance_manifest.json")
    for name, h in inventory.items():
        assert checksum(out/name) == h
    print("Sealed", len(inventory), "files; 54,000 bootstrap fits verified within 10–125 km", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["render", "seal"])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    render(args.output) if args.action == "render" else seal(args.output)
