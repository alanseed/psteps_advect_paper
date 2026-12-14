"""Compare dense interpolation on the frozen five-case Sydney backward-LK panel."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import pysteps
from pysteps.utils.cleansing import decluster
from pysteps.utils.interpolate import idwinterp2d
import replay_sydney_selection as base

OUT = base.ROOT / "lk_observed_interpolation_v1"
METHODS = ("matern", "idw", "native_idw")
METRICS = ("hits", "misses", "false_alarms")


def fields(row):
    current = base.rain(row.current)
    pair = np.stack([current, base.rain(row.previous)])
    transformed = base.DBTransformer(threshold=1.).transform(pair)
    settings = base.resolved_lk_parameters()
    settings["fd_kwargs"]["max_corners"] = 1000
    tracks = base.extract_sparse_vectors(transformed, parameters=settings)
    xy, uv = tracks.accepted_xy, tracks.accepted_uv
    assert len(xy) == row.ordinary_tracks and len(tracks.xy) == row.current_tracks
    # On the 1-km grid, km per five-minute step equals pixels per step.
    matern = base.interpolate_accepted_lk(xy, uv * 1000 / 300, current.shape,
                                          pixel_size_metres=1000) * 300 / 1000
    centres, vectors = decluster(xy, uv, settings["decl_scale"])
    xgrid = np.arange(current.shape[1])
    ygrid = np.arange(current.shape[0])
    kwargs = settings["interp_kwargs"]
    return current, (matern, idwinterp2d(xy, uv, xgrid, ygrid, **kwargs),
                     idwinterp2d(centres, vectors, xgrid, ygrid, **kwargs)), len(centres)


def batch(job):
    index, frame = job
    path = OUT / "checkpoints" / f"{index:03}.csv"
    if path.exists():
        assert pd.read_csv(path).issue_utc.tolist() == frame.issue_utc.tolist()
        return
    rows = []
    for r in frame.itertuples():
        current, dense, n = fields(r)
        target = base.rain(r.target)
        forecasts = [base.transport(current, grid) for grid in dense]
        valid = np.isfinite(target) & np.all(np.isfinite(forecasts), axis=0)
        assert valid.any()
        result = {key: getattr(r, key) for key in ("case", "issue_utc", "verifying_utc", "stratum", "ordinary_tracks")}
        result.update(declustered_tracks=n, common_pixels=int(valid.sum()))
        for method, forecast in zip(METHODS, forecasts):
            for t in (1, 5):
                for key, value in zip(METRICS, base.counts(forecast, target, valid, t)):
                    result[f"{method}_{t}_{key}"] = value
        rows.append(result)
    base.atomic_csv(pd.DataFrame(rows), path)


def main():
    path = base.OUT / "issue_inventory.csv"
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == json.loads((base.OUT / "freeze.json").read_text())["inventory_sha256"]
    inv = pd.read_csv(path)
    panel = inv[inv.case.notna() & inv.eligibility.eq("eligible")]
    assert panel.issue_utc.is_unique and len(panel) == 2039
    (OUT / "checkpoints").mkdir(parents=True, exist_ok=True)
    manifest = dict(inventory_sha256=digest, python=sys.version, pysteps=pysteps.__file__,
                    sources={p.name: sha256(p.read_bytes()).hexdigest() for p in
                             (Path(__file__), Path(base.__file__))})
    freeze = OUT / "manifest.json"
    if freeze.exists():
        assert json.loads(freeze.read_text()) == manifest
    else:
        freeze.write_text(json.dumps(manifest, indent=2))
    chunks = [panel.iloc[i:i+12] for i in range(0, len(panel), 12)]
    with ProcessPoolExecutor(12) as pool:
        list(pool.map(batch, enumerate(chunks)))
    counts = pd.concat([pd.read_csv(OUT / "checkpoints" / f"{i:03}.csv") for i in range(len(chunks))])
    assert counts.issue_utc.tolist() == panel.issue_utc.tolist()
    base.atomic_csv(counts, OUT / "per_issue_counts.csv")
    rows = []
    for case in ["all", *counts.case.unique()]:
        storm = counts if case == "all" else counts[counts.case == case]
        for stratum in ["all", *storm.stratum.unique()]:
            group = storm if stratum == "all" else storm[storm.stratum == stratum]
            for t in (1, 5):
                row = dict(case=case, stratum=stratum, threshold=t, pairs=len(group))
                for method in METHODS:
                    totals = [group[f"{method}_{t}_{k}"].sum() for k in METRICS]
                    row[method] = totals[0] / sum(totals) if sum(totals) else np.nan
                rows.append(row)
    scores = pd.DataFrame(rows)
    base.atomic_csv(scores, OUT / "scores.csv")
    equal = scores[scores.case != "all"].groupby(["stratum", "threshold"])[list(METHODS)].mean()
    base.atomic_csv(equal.reset_index(), OUT / "equal_storm_scores.csv")
    print(equal)


if __name__ == "__main__":
    main()
