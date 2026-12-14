"""Independently reproduce a middle issue in each storm and check score totals."""
from datetime import datetime
import json

import numpy as np
import pandas as pd
from pysteps.motion.lucaskanade import dense_lucaskanade

import replay_sydney_interpolation as run
from verify_sydney_selection_replay import bilinear

base = run.base
inv = pd.read_csv(base.OUT / "issue_inventory.csv").set_index("issue_utc")
scores = pd.read_csv(run.OUT / "per_issue_counts.csv").set_index("issue_utc")
eligible = inv[inv.case.notna() & inv.eligibility.eq("eligible")]
assert scores.index.is_unique and scores.index.equals(eligible.index)
checked = []
for _, group in scores.groupby("case"):
    issue = group.index[len(group)//2]
    row = inv.loc[issue]
    current = base.rain(row.current)
    target = base.rain(row.target)
    pair = base.DBTransformer(threshold=1.).transform(np.stack([current, base.rain(row.previous)]))
    settings = base.resolved_lk_parameters()
    settings["fd_kwargs"]["max_corners"] = 1000
    grids = [base.analysis(row.previous, row.current, datetime.fromisoformat(issue)).backward_displacement_km]
    for scale in (0, 8):
        settings["decl_scale"] = scale
        grids.append(dense_lucaskanade(pair, **settings))
    fields = [bilinear(current, grid) for grid in grids]
    valid = np.isfinite([target, *fields]).all(axis=0)
    assert valid.sum() == scores.at[issue, "common_pixels"]
    for method, field in zip(run.METHODS, fields):
        for t in (1, 5):
            labels = 2*(target[valid]>=t).astype(int) + (field[valid]>=t)
            _, f, m, h = np.bincount(labels, minlength=4)
            assert [h,m,f] == [scores.at[issue, f"{method}_{t}_{k}"] for k in run.METRICS]
    checked.append(issue)

summary = pd.read_csv(run.OUT / "scores.csv")
for r in summary.itertuples():
    subset = scores
    if r.case != "all":
        subset = subset[subset.case == r.case]
    if r.stratum != "all":
        subset = subset[subset.stratum == r.stratum]
    assert len(subset) == r.pairs
    for method in run.METHODS:
        totals = subset[[f"{method}_{r.threshold}_{k}" for k in run.METRICS]].to_numpy().sum(axis=0)
        np.testing.assert_allclose(totals[0]/totals.sum(), getattr(r, method))
equal = pd.read_csv(run.OUT / "equal_storm_scores.csv")
for r in equal.itertuples():
    cases = summary[(summary["case"]!="all") & (summary.stratum==r.stratum) & (summary.threshold==r.threshold)]
    assert len(cases) == 5
    for method in run.METHODS:
        np.testing.assert_allclose(np.mean(cases[method]), getattr(r, method))
print(json.dumps(dict(paired_issues=len(scores), independent_issues=checked, aggregate_rows=len(summary),
                      equal_storm_rows=len(equal)), indent=2))
