"""Read back all score totals; replay a mid-event pair in each case independently."""
import json
from datetime import datetime

import numpy as np
import pandas as pd
from replay_sydney_selection import OUT, STEP, analysis, rain


def bilinear(field, offset):
    y, x = np.indices(field.shape)
    x = x + offset[0]
    y = y + offset[1]
    inside = (x >= 0) & (x <= field.shape[1]-1) & (y >= 0) & (y <= field.shape[0]-1)
    x0 = np.clip(np.floor(x).astype(int), 0, field.shape[1]-1)
    y0 = np.clip(np.floor(y).astype(int), 0, field.shape[0]-1)
    x1 = np.minimum(x0+1, field.shape[1]-1)
    y1 = np.minimum(y0+1, field.shape[0]-1)
    a, b = x-x0, y-y0
    result = ((1-b)*((1-a)*field[y0,x0]+a*field[y0,x1])
              + b*((1-a)*field[y1,x0]+a*field[y1,x1]))
    return np.where(inside, result, np.nan)


def main():
    inventory = pd.read_csv(OUT/'issue_inventory.csv', keep_default_na=False)
    pairs = pd.read_csv(OUT/'per_issue_counts.csv')
    results = pd.read_csv(OUT/'scores.csv')
    equal = pd.read_csv(OUT/'equal_storm_scores.csv')
    edges = json.loads((OUT/'freeze.json').read_text())['edges']
    calib = inventory[(inventory.case=='') & (inventory.eligibility=='eligible') & (inventory.chi30!='')]
    np.testing.assert_allclose(calib.chi30.astype(float).quantile([1/3,2/3]), edges)
    finite = pairs.chi30.notna()
    expected = np.where(pairs.chi30<=edges[0], 'slow', np.where(pairs.chi30<=edges[1], 'middle','fast'))
    assert np.array_equal(pairs.stratum[finite],expected[finite]) and (pairs.stratum[~finite]=='undefined').all()
    assert pairs.issue_utc.is_unique and (pairs.common_pixels>0).all()
    assert set(pairs.issue_utc)==set(inventory.loc[(inventory.case!='') & (inventory.eligibility=='eligible'),'issue_utc'])
    for r in results.itertuples():
        subset = pairs
        if r.case!='all':
            subset = subset[subset.case==r.case]
        if r.stratum!='all':
            subset = subset[subset.stratum==r.stratum]
        assert len(subset)==r.pairs and sum(subset.common_pixels)==r.common_pixels
        for method in ['ordinary','selected']:
            vals = [sum(subset[f'{method}_{r.threshold_mm_h}_{k}']) for k in ['hits','misses','false_alarms']]
            assert vals==[getattr(r,f'{method}_{k}') for k in ['hits','misses','false_alarms']]
            if sum(vals):
                np.testing.assert_allclose(vals[0]/sum(vals),getattr(r,method+'_csi'))
    for r in equal.itertuples():
        group=results[(results.case!='all') & (results.stratum==r.stratum) & (results.threshold_mm_h==r.threshold_mm_h)]
        assert group.delta_csi.count()==r.contributing_cases
        np.testing.assert_allclose(group.delta_csi.mean(), r.delta_csi, atol=1e-14)
    verified = []
    for _, group in pairs.groupby('case'):
        row = group.iloc[len(group)//2]
        raw = inventory.loc[inventory.issue_utc==row.issue_utc].iloc[0]
        t = datetime.fromisoformat(row.issue_utc)
        hist = analysis(raw.history, raw.previous, t-STEP).history
        current = rain(raw.current)
        target = rain(raw.target)
        preds = []
        for old in (None,hist):
            a = analysis(raw.previous, raw.current, t, old)
            preds.append(bilinear(current,a.backward_displacement_km))
        valid = np.isfinite(target+preds[0]+preds[1])
        assert valid.sum()==row.common_pixels
        for method, field in zip(['ordinary','selected'],preds):
            for threshold in [1,5]:
                labels = 2*(target[valid]>=threshold).astype(int)+(field[valid]>=threshold)
                _, false, miss, hit = np.bincount(labels,minlength=4)
                assert [hit,miss,false]==[row[f'{method}_{threshold}_{k}'] for k in ['hits','misses','false_alarms']]
        verified.append(row.issue_utc)
    print(json.dumps(dict(paired_times=len(pairs),aggregate_rows=len(results),
                          equal_storm_rows=len(equal),independent_replays=verified),indent=2))


if __name__=='__main__':
    main()
