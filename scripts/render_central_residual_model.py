#!/usr/bin/env python
"""Review figures, parameter export and report for bounded central structure."""
import argparse
from pathlib import Path
import json
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.central_residual_model import exponential,LOG20
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write

ROOT=Path(__file__).resolve().parents[1]


def render(out):
    c=json.loads((out/'experiment.json').read_text());p=Path(c['parent']);s=json.loads((p/'summary.json').read_text());fits=json.loads((out/'fits.json').read_text());v=json.loads((out/'verification.json').read_text());assert v['passed']
    rows=fits['rows'];lookup={(q['rate'],q['condition'],q['component']):q for q in rows};rates=['slow','median','fast'];conditions=['transport','evolving']
    edges=np.asarray(s['lag_edges_km']);mid=(edges[:-1]+edges[1:])/2;mask=(edges[:-1]>=20)&(edges[1:]<=100);h=np.linspace(20,100,161)
    empirical=np.asarray(s['fixed_cohort_mean'],float)[:,:,2].mean(axis=2)
    folder=ROOT/'figs/central_residual_model';folder.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    params=np.load(out/'parameter_bootstrap.npz')
    with np.load(p/'bootstrap_curves.npz') as z:curves=z['fixed_curves'][:,:,:,2].mean(axis=3)
    def save(fig,name,caption):
        for suffix in ['.png','.pdf']:fig.savefig((folder/name).with_suffix(suffix),dpi=220)
        plt.close(fig);(folder/(name+'_caption.txt')).write_text(caption+'\n')
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for ci,condition in enumerate(conditions):
        for ri,rate in enumerate(rates):
            q=lookup[(rate,condition,'mean')];f=q['fit'];key=f'{rate}_{condition}_mean';ax=axes[ci,ri]
            low,high=np.nanquantile(curves[:,ri,ci],[.025,.975],axis=0)
            ax.fill_between(mid[mask],low[mask],high[mask],color='.8',alpha=.6,label='Median curve: bootstrap')
            ax.plot(mid[mask],empirical[ri,ci,mask],'o',color='black',ms=4,label='Median increment')
            ax.plot(h,exponential(h,f['intercept'],f['partial_sill'],f['range95']),color='#0072B2',label='Bounded exponential')
            a=params[key+'_intercept'];b=params[key+'_partial_sill'];r=params[key+'_range95'];r=np.where(np.isfinite(r),r,100.)
            predicted=a[:,None]+b[:,None]*(-np.expm1(-LOG20*h[None]/r[:,None]));lo,hi=np.quantile(predicted,[.025,.975],axis=0)
            ax.fill_between(h,lo,hi,color='#0072B2',alpha=.13)
            ax.plot(h,f['linear_intercept']+f['linear_slope']*h,'--',color='#D55E00',label='Linear benchmark')
            cap=' (cap)' if f['at_upper_bound'] else ''
            ax.set(xlabel='Separation (km)',ylabel='Central semivariance (m²/s²)',title=f'{rate.capitalize()}: {condition}; r95={f["range95"]:g} km{cap}',xlim=(20,100))
    axes[0,0].legend(frameon=False,fontsize=7)
    save(fig,'bounded_fits','Median-increment central residual structure on fields supported in every 20–100 km lag bin. Components are estimated separately and averaged before this mean-curve fit. Black points and grey intervals show empirical central-scale estimates and pointwise 95% paired block-bootstrap intervals. Blue is a nonnegative-intercept exponential constrained to practical range r95<=100 km, with pointwise bootstrap fitted-curve shading; r95 is 95% decorrelation distance and scale=r95/log(20). Dashed orange is a nonnegative linear finite-lag benchmark. Neither the extrapolated intercept nor robust central sill is a validated post-QC error variance. Panels have independent vertical scales.')
    fig,axes=plt.subplots(1,3,figsize=(12,3.7),layout='constrained')
    for ri,rate in enumerate(rates):
        ax=axes[ri]
        for component,color,style in [('U','#009E73','-'),('V','#D55E00','--'),('mean','#0072B2','-')]:
            f=lookup[(rate,'evolving',component)]['fit'];a=np.asarray(f['profile_sse']);ax.plot(f['range_grid'],a/max(np.min(a),1e-15),style,color=color,label=component)
        ax.set(xlabel='Practical range r95 (km)',ylabel='Profile SSE / minimum',title=rate.capitalize(),yscale='log',xlim=(5,100));ax.axvline(100,color='.5',lw=.7)
    axes[0].legend(frameon=False)
    save(fig,'range_profiles','Profile residual sum of squares for bounded exponential fits to evolving-field median-increment semivariograms, with intercept and partial sill optimised at every range. Each curve is scaled by its own minimum and is a descriptive profile, not a likelihood-ratio confidence interval. U, V and component mean are separate fits on identical field cohorts. The 100 km practical-range endpoint is a constraint; a decreasing profile reaching it does not identify the physical range as 100 km.')
    fig,axes=plt.subplots(2,3,figsize=(12,6.5),layout='constrained')
    for ci,condition in enumerate(conditions):
        for ri,rate in enumerate(rates):
            q=lookup[(rate,condition,'mean')];r=params[f'{rate}_{condition}_mean_range95'];valid=np.isfinite(r)
            axes[ci,ri].hist(r[valid],bins=np.arange(5,105,5),weights=np.full(valid.sum(),.1),color='#0072B2',alpha=.8)
            axes[ci,ri].axvline(q['fit']['range95'],color='black',lw=1)
            axes[ci,ri].set(xlabel='Practical range r95 (km)',ylabel='Bootstrap draws (%)',title=f'{rate.capitalize()}: {condition}; {100*q["bootstrap_at_upper_fraction"]:.1f}% at cap',xlim=(5,100))
    save(fig,'bootstrap_ranges','Bounded practical-range estimates from the same 1000 stratified paired block resamples used by the parent robust analysis. Each panel fits the component-mean median-increment curve, with range grid 5–100 km at 0.5 km resolution. Titles give the exact fraction of fits at the 100 km cap; the last histogram bin also contains interior 95–99.5 km fits. The vertical line is the original point fit. Percentiles and boundary mass are conditional on the imposed bounds, not evidence that the true range lies below the cap.')
    params.close()
    compact=[]
    for q in rows:
        f=q['fit'];compact.append(dict(rate=q['rate'],condition=q['condition'],component=q['component'],positive_lag_intercept_m2_s2=f['intercept'],partial_sill_m2_s2=f['partial_sill'],central_sill_m2_s2=f['sill'],
            range95_km=f['range95'],exponential_scale_km=f['scale_km'],range95_interval=q['interval95']['range95'],upper_boundary_fraction=q['bootstrap_at_upper_fraction'],
            linear_intercept_m2_s2=f['linear_intercept'],linear_slope_m2_s2_per_km=f['linear_slope'],valid_description_lags_km=[20,100],range_interval_interior=q['range_interval_interior']))
    write(out/'central_model_parameters.json',dict(models=compact,range_definition=c['range_definition'],central_increment_scale_only=True,validated_post_qc_covariance=False,
        scope='Fixed six rainfall environments and original six motion settings, central residual scale; no detector or operational covariance validation.',parent_acceptance_sha256=c['parent_acceptance_sha256']))
    def table_rows(condition):
        result=[]
        for rate in rates:
            q=lookup[(rate,condition,'mean')];f=q['fit'];interval=q['interval95']['range95']
            result.append(f"| {rate} | {f['intercept']:.3f} | {f['partial_sill']:.3f} | {f['sill']:.3f} | {f['range95']:.1f} | {interval[0]:.1f}–{interval[2]:.1f} | {100*q['bootstrap_at_upper_fraction']:.1f}% |")
        return '\n'.join(result)
    sensitivities='\n'.join(f"| {rate} | "+' | '.join(f"{lookup[(rate,'evolving','mean')]['lag_window_sensitivities'][str(window)]['range95']:.1f}" for window in [60,80,100])+' |' for rate in rates)
    cv='\n'.join(f"| {rate} | {lookup[(rate,'evolving','mean')]['lag_band_prediction_mse']['exponential']:.5f} | {lookup[(rate,'evolving','mean')]['lag_band_prediction_mse']['linear']:.5f} |" for rate in rates)
    components='\n'.join(f"| {q['rate']} | {q['component']} | {q['fit']['range95']:.1f} | {q['interval95']['range95'][0]:.1f}–{q['interval95']['range95'][2]:.1f} | {100*q['bootstrap_at_upper_fraction']:.1f}% |" for q in rows if q['condition']=='evolving' and q['component']!='mean')
    text=rf'''# Bounded model of central LK residual structure

Completed 2026-12-01 using the sealed robust variogram archive. The median-increment semivariogram is fitted on the same fields throughout 20–100 km, separately for U, V and their component-mean curve. No observations, rain fractions, motion fields, tracking direction or eligibility decisions are changed. See the [protocol](central_residual_model_protocol.md).

## Result

The bounded exponential gives a useful smooth description of the slow and median evolving central curves, with point practical ranges 78 and 79 km. Their range uncertainty remains appreciable: 27.6% and 31.2% of bootstrap fits reach the cap. Fast evolution reaches the 100 km cap in the point fit and 64.1% of bootstrap fits, and the descriptive omitted-lag diagnostic favours the linear benchmark there. Thus the fast stationary range is unresolved under this constraint; its bounded exponential is a candidate regularisation, not an estimated 100 km physical cutoff.

## Model and parameter convention

For $h>0$, the stationary candidate is

$$\gamma(h)=c_0+c\left[1-\exp(-\log(20)h/r_{{95}})\right],\qquad 5\leq r_{{95}}\leq100\ \mathrm{{km}}.$$

The structured correlation is 0.05 at $r_{{95}}$. Conventional exponential scale is $r_{{95}}/\log(20)$, so the maximum scale is 33.38 km. Intercept and partial sill are constrained nonnegative; the model is zero at exactly zero lag. The positive-lag intercept extrapolates from 20 km and is not an identified physical nugget. The fitted central sill is $c_0+c$, a Gaussian-calibrated central-scale parameter rather than the full heavy-tail error variance.

Primary evolving fits to the component-mean curve; semivariance parameters are m²/s²:

| Evolution | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 100 km |
|---|---:|---:|---:|---:|---:|---:|
{table_rows('evolving')}

Reference transport controls, fitted with the same constraints:

| Evolution setting | Intercept | Partial sill | Central sill | Practical range (km) | Bootstrap range 2.5–97.5% (km) | Bootstrap at 100 km |
|---|---:|---:|---:|---:|---:|---:|
{table_rows('transport')}

![Bounded central structure fits](../figs/central_residual_model/bounded_fits.png)

The primary fixed-field cohort contains 907/841/756 evolving fields and 929/873/778 control fields for slow/median/fast settings, with all 36 rainfall-environment/motion cells represented. Aggregation remains equal fields within cells and supported cells equally. Fits use bin midpoints and equal bin weights; individual pair counts are not independent replicate information. Bootstrap inference conditions on the six fixed environments and original motion settings.

## Range resolution and components

![Range profiles](../figs/central_residual_model/range_profiles.png)

| Evolving rate | Component | Practical range (km) | Bootstrap range interval (km) | Bootstrap at cap |
|---|---|---:|---:|---:|
{components}

Separate U/V profiles reveal component differences that a component-mean curve can conceal. These are marginal component models; no cross-component covariance or directional anisotropy is fitted. An interior bootstrap interval is a descriptive resolution diagnostic, not covariance-family validation. A cap-contacting interval cannot establish that the underlying range is at most 100 km.

![Bootstrap ranges](../figs/central_residual_model/bootstrap_ranges.png)

## Lag-window and estimator sensitivities

Using shorter fit windows on the *same* field cohort, and keeping the same 100 km practical-range cap:

| Evolving rate | r95 fitted to 20–60 km | r95 fitted to 20–80 km | r95 fitted to 20–100 km |
|---|---:|---:|---:|
{sensitivities}

The growth in the fast-case range as longer lags are included reinforces its unresolved scale. A shorter window should not be selected merely because it gives an interior estimate. Point fits using ordinary and Cressie–Hawkins curves on the same cohort, plus median curves with lag-varying membership, are archived in `fits.json`; these are estimator/support sensitivities, not alternative independent datasets.

Omit each contiguous 20 km lag band, refit the remainder and predict the omitted bins. Equal-bin MSE, in squared semivariance units:

| Evolving rate | Exponential | Linear benchmark |
|---|---:|---:|
{cv}

This comparison describes interpolation/extrapolation of a correlated empirical curve. It is not independent prediction validation for LK errors. The linear benchmark has nonnegative intercept and slope and is retained as a finite-lag description; it supplies no stationary variance interpretation. For fast evolution, its component-mean parameters are intercept 1.7503 m²/s² and slope 0.01767 m²/s² per km over 20–100 km.

## How to use the outcome

`central_model_parameters.json` provides explicit candidate parameters and bounds for all 18 rate/condition/component fits. Slow and median evolving exponentials are useful summaries over the fitted domain, with uncertainty and cap frequencies carried forward. The fast exponential may be used as an explicitly bounded candidate, while the linear fit records the structure actually supported over this finite lag range. Neither replaces the ordinary second-moment curve or the separate accounting for large residuals.

The Gaussian controls in the parent robust analysis already show nonlinear-estimator/finite-support bias; no speculative correction is applied. These fits model central increment scale before a detector has been implemented. Their use as covariance after outlier removal must be evaluated against the retained error distribution and spatial coverage. No detector, kriging intervention, smoothness search, physical-nugget inference or manuscript edit is included.

## Verification and reproducibility

Five unit tests passed, covering exact known-parameter recovery, the practical-range convention, upper-bound detection, undefined range for a constant curve, independent nonnegative least squares and positive-definite stationary candidate covariance. All 18,000 bootstrap fits respect the imposed bounds. A separate SciPy NNLS reconstruction checked {v['independent_nnls_profiles']} profiles ({v['independent_profile_grid_fits']} individual grid fits), including every point estimate and first/last bootstrap draws; maximum SSE discrepancy was {v['maximum_profile_sse_difference']:.3g}.

Parent acceptance and input hashes were checked before execution. Final acceptance records deterministic numerical rerun and report/source snapshots. Archive: `{out}`. Figures have PNG/PDF versions and editable captions. The parent corrected and robust analyses remain sealed and unchanged.

The range-identification caution is consistent with [gstat fitting guidance](https://r-spatial.github.io/gstat/reference/fit.variogram.html), which explains why nearly linear variograms can leave stationary sill and range poorly determined.
'''
    (ROOT/'docs/central_residual_model_analysis.md').write_text(text)
    review=ROOT/'experiments/rainfall_observation/central_residual_model_v1';review.mkdir(parents=True,exist_ok=True)
    for name in ['experiment.json','execution.json','fits.json','verification.json','central_model_parameters.json']:shutil.copyfile(out/name,review/name)
    (review/'README.md').write_text('# Bounded central residual structure\n\nSee [report](../../../docs/central_residual_model_analysis.md) and [protocol](../../../docs/central_residual_model_protocol.md). The practical range is 95% decorrelation distance and is capped at100 km. Parameters describe central increment scale, not a validated post-QC covariance. Full paired bootstrap parameters remain in the external archive named in the report.\n')
    shutil.copyfile(__file__,out/'render_source.py');print('Three review figures, parameter export and report complete',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();render(args.output)
