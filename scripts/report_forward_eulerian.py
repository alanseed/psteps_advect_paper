"""Aggregate whole storms and render the forward Eulerian temporal curves."""
from hashlib import sha256
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from forward_eulerian_curves import ROOT, OUT, ARCH, GROUPS, STATS, SEED

FIG = ROOT/'figs/paper_figs'
STEM = 'forward_eulerian_temporal_semivariograms'


def plot(panel_groups, table, filename):
    fig, axes = plt.subplots(1, len(panel_groups), sharey=True, figsize=(5.9 if len(panel_groups)==1 else 4.15*len(panel_groups), 3.8),
                             layout='constrained', squeeze=False)
    for ax, (group, title) in zip(axes.flat, panel_groups):
        rows = table[table.population == group]
        for c, colour, style in [('u','0.12','-'), ('v','0.42','--')]:
            y = 'gamma_' + c
            ax.fill_between(rows.lag_minutes, rows[y+'_lo'], rows[y+'_hi'], color=colour, alpha=.12, lw=0)
            ax.plot(rows.lag_minutes, rows[y], style, color=colour, label=c.upper(), lw=1.8)
        ax.set(xlabel='Time lag (min)', ylabel='Semivariance (m² s⁻²)', xticks=[5,15,30,45,60],
               ylim=(0,None), title=title)
        ax.spines[['right','top']].set_visible(False)
        ax.grid(color='0.86', lw=.6)
        ax.legend(frameon=False)
    for ext in ['pdf','png']:
        fig.savefig(FIG/(filename+'.'+ext), dpi=320)
    plt.close(fig)


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    paths = sorted((OUT/'storms').glob('*.npz'))
    assert len(paths) == 107
    draws = rng.integers(len(paths), size=(2000, len(paths)))
    arrays, sigs, records, available = [], set(), 0, 0
    for path in paths:
        with np.load(path) as z:
            arrays.append(z['stats'])
            sigs.add(z['signature'].item())
            records += int(z['records'])
            available += int(z['available'])
    script = ROOT/'scripts/forward_eulerian_curves.py'
    assert sigs == {sha256(script.read_bytes()+(ARCH/'manifest.json').read_bytes()).hexdigest()}
    assert (records, available) == (23134, 23112)
    stats = np.stack(arrays)
    # Distances partition the endpoint-wet cells; the fixed cohort must be identical at every lag.
    np.testing.assert_array_equal(stats[:,:,2:5,1].sum(axis=2),stats[:,:,0,1])
    assert np.all(stats[:,:,1,1] <= stats[:,:,0,1])
    assert np.all(np.diff(stats[:,:,5,:2],axis=1)==0)
    np.testing.assert_allclose(stats[:,0,0,:6],stats[:,0,1,:6])
    rows, per_storm = [], []
    for k in range(12):
        for j, population in enumerate(GROUPS):
            a = stats[:,k,j]
            valid = a[:,0] > 0
            row = dict(lag_minutes=(k+1)*5, population=population, storms=int(valid.sum()),
                       time_pairs=int(a[:,0].sum()), wet_cell_pairs=int(a[:,1].sum()),
                       actual_lag_min_seconds=a[valid,6].min(), actual_lag_max_seconds=a[valid,7].max())
            estimates = np.full((len(paths),4),np.nan)
            estimates[valid] = a[valid,2:6]/a[valid,:1]
            for sid, path in enumerate(paths):
                per_storm.append(dict(storm=path.stem, lag_minutes=(k+1)*5, population=population,
                                      time_pairs=int(a[sid,0]), wet_cell_pairs=int(a[sid,1]),
                                      **dict(zip(STATS[2:6], estimates[sid]))))
            for i, name in enumerate(STATS[2:6]):
                y = estimates[:,i]
                row[name] = np.nanmean(y)
                lo, hi = np.quantile(np.nanmean(y[draws],axis=1),[.025,.975])
                row[name+'_lo'], row[name+'_hi'] = lo, hi
            rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(FIG/(STEM+'_curves.csv'),index=False)
    pd.DataFrame(per_storm).to_csv(OUT/'per_storm.csv',index=False)
    plot([('endpoints','')],table,STEM)
    plot([('continuous','Continuous rain'),('fixed_cohort','Fixed 60-minute cohort')],table,STEM+'_sensitivity')
    plot([('distance_0_10','Up to 10 km'),('distance_10_25','Over 10 to 25 km'),
          ('distance_over25','Over 25 km')],table,STEM+'_distance')
    caption = ('Eulerian temporal semivariograms of the eastward (U, solid) and northward (V, dashed) '
               'components of forward Lucas–Kanade velocity in the 2025 Sydney storm catalogue. '
               'Each value is half the mean squared change in the archived Matérn ordinary-kriging analysis '
               'at the same 1 km grid cells. Rain rate exceeded 1 mm h⁻¹ at both track-origin times and '
               'both input images of each endpoint analysis had observed coverage at those cells. '
               'Spatial means were averaged equally over eligible time pairs within each storm, then equally '
               'over contributing storms. Shading gives pointwise 95% intervals from 2,000 whole-storm '
               'bootstrap resamples. Time lags are nominal.\n')
    (FIG/(STEM+'_caption.txt')).write_text(caption)
    (FIG/(STEM+'_sensitivity_caption.txt')).write_text(caption+
        'Left: rain also exceeds 1 mm h⁻¹ at every intervening scan. Right: all lags use the same '
        'end times and cells, wet and supported in all 13 successive analyses over 60 minutes.\n')
    (FIG/(STEM+'_distance_caption.txt')).write_text(caption+
        'Panels group wet cells by the larger of the two distances to the nearest accepted '
        'LK origin in the respective endpoint analysis. Support counts vary by band and lag.\n')
    manifest = dict(source=ARCH.name,source_manifest_sha256=sha256((ARCH/'manifest.json').read_bytes()).hexdigest(),
                    checkpoint_signature=sigs.pop(), bootstrap_seed=SEED, storms=len(paths), records=records,
                    available=available, missing=records-available)
    (OUT/'report.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(table.query("population=='endpoints'").to_string(index=False))


if __name__ == '__main__':
    main()
