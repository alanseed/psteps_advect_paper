#!/usr/bin/env python
"""Summarise immutable paired members and render untruncated pilot figures."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.lk_variograms import clean
from psteps_advect.synthetic_lk import ARCHIVE, ROOT, SETTINGS
from psteps_advect.spatial_structure import EDGES
from psteps_advect.lk_scaling import distance_matrix,fit_power


def main(archive):
    ensure_writable(archive)
    config=json.loads((archive/'experiment.json').read_text())
    with np.load(archive/'structure_functions.npz',allow_pickle=False) as z:
        curves=z['curves'];weights=z['weights'];labels=z['labels']
    def pick(cond,w,level,kind):
        return (labels[:,1]==cond)&(labels[:,2]==str(w))&(labels[:,3]==str(level))&(labels[:,4]==kind)
    rows=[];quality=[]
    for m in range(config['members']):
        f=archive/f'member_{m:02d}.npz'
        if sha256(f.read_bytes()).hexdigest()!=(archive/f'member_{m:02d}.sha256').read_text().strip():raise ValueError('Checksum')
        with np.load(f,allow_pickle=False) as z:
            quality.append(dict(member=m,war_before=float(np.mean(z['before_dbr']>=0)),
                war_transport=float(np.mean(z['after_dbr'][0]>=0)),war_evolving=float(np.mean(z['after_dbr'][1]>=0)),
                crop_mean_prescribed_velocity_m_s=z['prescribed_velocity'].mean((1,2)),
                crop_stdev_prescribed_velocity_m_s=z['prescribed_velocity'].std((1,2)),
                max_inverse_residual_pixels=float(z['max_inverse_residual_pixels']),
                resolved_parameters=json.loads(str(z['resolved_parameters_json']))))
    for cond in config['conditions']:
        for w,level in SETTINGS:
            for pop in ['common','common_accepted','accepted','tracked']:
                obs=pick(cond,w,level,'lk_'+pop);truth=pick(cond,w,level,'interval_'+pop)
                if obs.sum()!=config['members'] or truth.sum()!=config['members']:raise ValueError('Incomplete member inventory')
                mean=np.nanmean(curves[obs],axis=0);reference=np.nanmean(curves[truth],axis=0)
                matrix=distance_matrix(np.mean(weights[obs],axis=0))
                row=dict(condition=cond,window=w,max_level=level,population=pop,
                    mean_s2=mean,truth_s2=reference,ratio_to_sampled_truth=mean/reference,
                    fits={},truth_fits={})
                for lo,hi in [(5,30),(30,100)]:
                    key=f'{lo}-{hi}'
                    row['fits'][key]=fit_power(mean,matrix,(lo,hi))
                    row['truth_fits'][key]=fit_power(reference,matrix,(lo,hi))
                rows.append(row)
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    h=(EDGES[:-1]+EDGES[1:])/2
    for pop,suffix in [('common',''),('common_accepted','_accepted')]:
        fig,axes=plt.subplots(2,2,figsize=(7.1,5.7),sharex=True,sharey='row',layout='constrained')
        for c,cond in enumerate(config['conditions']):
            top,bottom=axes[:,c]
            for w,level in SETTINGS[:3]:
                row=next(r for r in rows if r['condition']==cond and r['window']==w and r['max_level']==level and r['population']==pop)
                ls={15:':',31:'-',61:'--'}[w]
                top.loglog(h,row['mean_s2'],ls,color='black',label=f'{w} pixels')
                bottom.semilogx(h,row['ratio_to_sampled_truth'],ls,color='black')
            top.loglog(h,row['truth_s2'],color='.55',lw=2,label='Sampled transport truth')
            top.loglog(h,np.mean(curves[labels[:,4]=='dense_interval'],axis=0),color='.55',ls='-.',label='Full-grid transport truth')
            top.set_title(['Transport only','With rainfall evolution'][c]);top.set_xlim(5,100)
            bottom.axhline(1,color='.6',lw=.6);bottom.set_xlabel('Separation (km)')
            top.grid(alpha=.15);bottom.grid(alpha=.15)
        visible=(h>=5)&(h<=100)
        maximum=max(np.nanmax(r['ratio_to_sampled_truth'][visible]) for r in rows if r['population']==pop and r['max_level']==2)
        axes[1,0].set_ylim(0,1.08*maximum)
        axes[0,0].set_ylabel('Standardised $S_2(h)$');axes[1,0].set_ylabel('LK / sampled-truth $S_2$')
        axes[0,0].legend(frameon=False,fontsize=7)
        name='lk_synthetic_window_attribution'+suffix
        for ext in ['pdf','png']:fig.savefig(ROOT/f'figs/{name}.{ext}',dpi=400)
        plt.close(fig)
        population=("successfully tracked and accepted by the outlier filter in every setting" if pop=='common_accepted'
            else "successfully tracked in every setting, before outlier removal")
        caption=(
            'Paired synthetic Lucas–Kanade window attribution pilot. Six independent realisations prescribe static, '
            'independent Gaussian U and V fields with a single full-plane spectral-density exponent of 2.562662, '
            'without an imposed 30 km motion-spectrum break. Rainfall parameters are derived from a representative '
            '29 April 2025 Sydney field. Rain and motion are generated on a 1,000 × 1,000 km parent; statistics use '
            'the central 250 × 250 km at 1 km resolution. Left: one five-minute transport step of the dBR image. '
            'Right: a cascade AR2 rainfall-evolution step, including transport and marginal normalisation, after '
            '24 burn-in steps. The two conditions start from identical rain and prescribed motion within each member. '
            'Black curves show 15-, 31- and 61-pixel tracking windows, with common maximum pyramid level 2 '
            '(levels 0–2); other LK settings are fixed, including the 1,000-feature limit. '
            'Top: shared standardised second-order structure functions, averaging separately standardised U/V '
            'components and independent members equally. The sample comprises source locations '+population+
            ', including the operational 31-pixel/maximum-level-3 control. The grey solid curve uses effective '
            'transport truth at exactly those locations; grey dash-dot uses every grid-point pair. Truth is obtained '
            'by inverting the numerical backward transport map, rather than assuming local prescribed velocity '
            'times timestep equals finite-interval displacement. Bottom: LK structure function divided by sampled '
            'transport-truth structure function. Separate standardisation makes these ratios comparisons of shape, '
            'not physical variance. Classical squared increments use the observational separation bins, at least '
            '20 vectors and 30 pairs per bin; components use population standard deviations. Curves are placed at '
            'bin midpoints. The truth and LK populations use identical coordinates, avoiding a feature-location '
            'difference between those curves. Finite-grid, crop and numerical transport effects remain, and rainfall '
            'retains its 15 km spectral break. The companion figure compares the alternative common-track population; '
            'each-setting populations, the additional pyramid-level control, physical-unit departures and all member '
            'fields are archived. Six members provide a qualitative pilot, without confidence bands, a formal '
            'breakpoint test or parameter optimisation. Growth and decay contribute to apparent rainfall motion '
            'and are not automatically tracking error; these fields do not represent wind velocity.\n')
        (ROOT/f'figs/{name}_caption.txt').write_text(caption)
    dense={}
    for kind in ['dense_prescribed','dense_interval']:
        mask=labels[:,4]==kind;mean=np.mean(curves[mask],axis=0);matrix=distance_matrix(np.mean(weights[mask],axis=0))
        dense[kind]=dict(mean_s2=mean,fits={f'{lo}-{hi}':fit_power(mean,matrix,(lo,hi)) for lo,hi in [(5,30),(30,100)]})
    atomic_json(archive/'pilot_diagnostics.json',clean(dict(quality=quality,spatial_summaries=rows,dense_truth=dense)))
    prov=json.loads((ROOT/'figs/lk_synthetic_window_attribution_provenance.json').read_text())
    prov.update(figure_script=str(Path(__file__).resolve()),figure_script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        numerical_cache_sha256=sha256((archive/'structure_functions.npz').read_bytes()).hexdigest())
    atomic_json(ROOT/'figs/lk_synthetic_window_attribution_provenance.json',prov)
    # Compact review table: common accepted population, average per-member errors.
    metrics=json.loads((archive/'tracking_metrics.json').read_text())
    lines=['| Condition | Window / max level | Common accepted n (range) | Transport-reference RMSE (m/s) | Short / long exponent |',
           '|---|---:|---:|---:|---:|']
    for cond in config['conditions']:
        for w,level in SETTINGS:
            rr=[r for r in metrics if r['condition']==cond and r['window']==w and r['max_level']==level and r['population']=='common_accepted']
            row=next(r for r in rows if r['condition']==cond and r['window']==w and r['max_level']==level and r['population']=='common_accepted')
            lines.append(f'| {cond} | {w} / {level} | {min(r["n"] for r in rr)}–{max(r["n"] for r in rr)} | {np.mean([r["rmse_m_s"] for r in rr]):.3f} | {row["fits"]["5-30"]["exponent"]:.3f} / {row["fits"]["30-100"]["exponent"]:.3f} |')
    (archive/'review_table.md').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE);main(p.parse_args().archive)
