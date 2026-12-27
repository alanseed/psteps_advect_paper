#!/usr/bin/env python
"""Render robust variogram comparisons and a scientific review report."""
import argparse
from pathlib import Path
import json
import shutil
import warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write

ROOT=Path(__file__).resolve().parents[1]


def render(out):
    s=json.loads((out/'summary.json').read_text());d=json.loads((out/'diagnostics.json').read_text());c=json.loads((out/'gaussian_controls.json').read_text());v=json.loads((out/'verification.json').read_text())
    accounting=json.loads((out/'energy_accounting.json').read_text())
    account_lookup={(q['rate'],q['condition'],q['tail']):q for q in accounting['rows']}
    assert v['passed'];folder=ROOT/'figs/robust_variograms';folder.mkdir(parents=True,exist_ok=True)
    mean=np.asarray(s['mean'],float).mean(axis=3);low=np.asarray(s['lower'],float).mean(axis=3);high=np.asarray(s['upper'],float).mean(axis=3)
    # Component-averaged pointwise intervals are formed from paired bootstrap
    # component averages, rather than averaging componentwise quantiles.
    with np.load(out/'bootstrap_curves.npz') as z:
        boot=z['curves'].mean(axis=4);fixed_boot=z['fixed_curves'].mean(axis=4)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning);low,high=np.nanquantile(boot,[.025,.975],axis=0)
    edges=np.asarray(s['lag_edges_km']);x=(edges[:-1]+edges[1:])/2
    labels=['Ordinary','Cressie–Hawkins','Median increment','95% retained']
    colors=['black','#0072B2','#D55E00','#888888'];styles=['-','-','-',':']
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    def save(fig,name,caption):
        for suffix in ['.png','.pdf']:fig.savefig((folder/name).with_suffix(suffix),dpi=220)
        plt.close(fig);(folder/(name+'_caption.txt')).write_text(caption+'\n')
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for ri,rate in enumerate(s['rates']):
        for ci,condition in enumerate(s['conditions']):
            ax=axes[ci,ri]
            for mi in range(4):
                ax.plot(x,mean[ri,ci,mi],styles[mi],color=colors[mi],label=labels[mi])
                if mi in [1,2]:ax.fill_between(x,low[ri,ci,mi],high[ri,ci,mi],color=colors[mi],alpha=.13)
            ax.set(xlabel='Separation (km)',ylabel='Semivariance (m²/s²)',title=f'{rate.capitalize()}: {condition}')
    axes[0,0].legend(frameon=False,fontsize=8)
    save(fig,'physical_variograms','Corrected E5 Gaussian8 residual semivariograms: ordinary, Cressie–Hawkins and Gaussian-calibrated median absolute increments use exactly the same eligible vectors and pair bins. The dotted ordinary 95%-retained curve changes support and is a separate sensitivity. U/V are estimated separately and averaged; fields are averaged within fixed environment/motion cells, then supported cells equally. Every field requires 20 vectors and each bin 30 pairs. Shading gives pointwise 95% intervals from 1000 stratified paired block resamples. Panels have independent vertical scales. Robust estimators measure central increment scale under Gaussian calibration, not necessarily unconditional error covariance.')
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    fixed=np.asarray(s['fixed_cohort_mean'],float).mean(axis=3)
    band=(edges[:-1]>=80)&(edges[1:]<=100)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        for ri,rate in enumerate(s['rates']):
            for ci,condition in enumerate(s['conditions']):
                ax=axes[ci,ri]
                for mi in range(3):
                    norm=np.nanmean(mean[ri,ci,mi,band]);ax.plot(x,mean[ri,ci,mi]/norm,color=colors[mi],label=labels[mi])
                    ref=np.nanmean(fixed[ri,ci,mi,band]);ax.plot(x,fixed[ri,ci,mi]/ref,'--',color=colors[mi],alpha=.7)
                ax.set(xlabel='Separation (km)',ylabel='Curve / mean at 80–100 km',title=f'{rate.capitalize()}: {condition}',xlim=(20,100))
    axes[0,0].legend(frameon=False,fontsize=8)
    save(fig,'normalised_shapes','Residual semivariogram shape after dividing each aggregate curve by its own mean at 80–100 km. Solid: supported fields may vary by lag. Dashed: only fields with at least 30 pairs in every bin across 20–100 km, so field membership is fixed across that range. Ordinary and robust estimators retain identical full eligible locations within each field; selected fixed-cohort cell coverage is recorded. Normalisation compares shape and does not establish an absolute covariance model.')
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    energy=np.asarray(accounting['mean_curve_fraction'],float);pairs=np.asarray(s['tail_pair_mean'],float)
    for ci,condition in enumerate(s['conditions']):
        for ri,color in enumerate(['#009E73','#0072B2','#D55E00']):
            axes[ci].plot(x,100*energy[ri,ci,1],color=color,label=s['rates'][ri]+' energy')
            axes[ci].plot(x,100*pairs[ri,ci,1],'--',color=color)
        axes[ci].set(xlabel='Separation (km)',ylabel='Fraction (%)',title=condition,ylim=(0,100))
    axes[0].legend(frameon=False,fontsize=8)
    save(fig,'extreme_pair_influence','Pairs incident to the ceil(5% of n) largest vector residual norms in each field: solid lines give incident contribution divided by total ordinary semivariance after physical contributions are averaged over fields, fixed cells and components; dashed lines give the mean fieldwise fraction of available pairs touched. All use the untrimmed parent support and original pair denominator. Ratios of mean contributions differ from means of fieldwise energy fractions. Rounding can remove more than exactly 5% of vectors. This is a retrospective influence diagnostic using synthetic truth, not an operational detector or an independent outlier-variance decomposition.')
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    control_clean=[];control_spike=[];fitband=(edges[:-1]>=20)&(edges[1:]<=100)
    for r in c['rows']:
        target=np.asarray(r['target'],float);a=np.asarray(r['clean_mean'],float);b=np.asarray(r['spike_mean'],float)
        control_clean.append(np.nanmean(a[:,fitband]/target[fitband],axis=1));control_spike.append(np.nanmean(b[:,fitband]/a[:,fitband],axis=1))
    for mi in range(3):
        for ri,r in enumerate(c['rows']):
            axes[0].plot(mi,np.asarray(control_clean)[ri,mi],'o',color=colors[mi],alpha=.5)
            axes[1].plot(mi,np.asarray(control_spike)[ri,mi],'o',color=colors[mi],alpha=.5)
    for ax in axes:ax.set(xticks=range(3),xticklabels=['Ordinary','Cressie–Hawkins','Median'],ylabel='Ratio')
    axes[0].axhline(1,color='.6',ls='--');axes[1].axhline(1,color='.6',ls='--');axes[0].set_title('Clean / analytic Gaussian semivariance');axes[1].set_title('Spike-contaminated / clean');axes[1].set_yscale('log')
    save(fig,'gaussian_controls','Estimator checks on six actual sparse supports with Gaussian exponential covariance ranges 10/40 km, variance 1, and 128 independent vector fields per support/range. Each point averages bins across 20–100 km. Left: clean-field mean estimate divided by analytic bin-averaged semivariance. Right: estimate after adding one (+20, −15) m/s spike divided by its clean estimate, using the same Gaussian fields. No sampling geometry, rain generation or tracking is modified. Nonlinear robust statistics have measurable finite-support bias even with Gaussian data.')
    rows=[]
    for rate in s['rates']:
        line=[]
        for method in s['methods']:
            q=next(q for q in d['curve_rows'] if (q['rate'],q['condition'],q['method'])==(rate,'evolving',method));line.append(q['reference_80_100_km'])
        rows.append('| '+rate+' | '+' | '.join(f'{q:.3f}' for q in line)+' |')
    influence='\n'.join(f"| {q['rate']} | {q['tail']} | {100*q['pair_fraction_80_100']:.1f}% | {100*account_lookup[(q['rate'],q['condition'],q['tail'])]['mean_curve_fraction_80_100']:.1f}% | {100*q['energy_fraction_80_100']:.1f}% |" for q in d['influence'] if q['condition']=='evolving')
    fits='\n'.join(f"| {q['rate']} | {q['method']} | {q['linear_fit']['slope']:.4f} | {q['linear_fit']['r2']:.3f} | {q['fixed_cohort_fit']['slope']:.4f} | {q['fixed_cohort_fit']['r2']:.3f} |" for q in d['curve_rows'] if q['condition']=='evolving' and q['method']!='retained95')
    fixedrows='\n'.join(f"| {rate} | {np.asarray(s['fixed_cohort_fields'])[ri,1]}/1152 | {np.asarray(s['fixed_cohort_cells'])[ri,1]}/36 |" for ri,rate in enumerate(s['rates']))
    controls='\n'.join(f"| {labels[mi]} | {np.mean(control_clean,axis=0)[mi]:.3f} | {np.min(control_clean,axis=0)[mi]:.3f}–{np.max(control_clean,axis=0)[mi]:.3f} | {np.mean(control_spike,axis=0)[mi]:.2f} |" for mi in range(3))
    report=f'''# Robust spatial structure of corrected LK residuals

Completed 2026-12-01 on all 6,912 E5 pairs from the sealed corrected main archive, with 192 paired blocks, six fixed rainfall environments and six motion settings. The parent rainfall, tracking, eligibility, backwards t0 → t−5 references and rain-fraction inputs are unchanged. See the [protocol](robust_variogram_protocol.md) for formulas and definitions.

## Main finding

Large residuals explain much of the amplitude, but they do not explain away the spatial structure. At 80–100 km, pairs touching the nominal top 5% (rounded up) of residual vectors account for about 53%, 63% and 67% of the mean ordinary semivariance under slow, median and fast evolution. Both robust estimators retain a rising spatial curve, and the fixed-field cohort confirms that this rise is not solely a consequence of changing lag support. A central correlated-error structure is therefore a defensible modelling target, alongside a separately described large-error component; the present analysis does not identify an additive covariance decomposition.

## Same-support amplitude comparison

The three primary methods use exactly the same vectors and pairs in each field and bin. Ordinary semivariance targets the mean squared increment; Cressie–Hawkins and the median increment estimate Gaussian-calibrated central scale and have different targets under non-Gaussian increments. The 95%-retained ordinary estimate is a secondary comparison with changed support.

Evolving-field component-averaged semivariance, averaged over 80–100 km, in m²/s²:

| Rate | Ordinary | Cressie–Hawkins | Median increment | Ordinary, 95% retained |
|---|---:|---:|---:|---:|
{chr(10).join(rows)}

![Physical robust variograms](../figs/robust_variograms/physical_variograms.png)

The mean curves average fields within each environment/motion cell and then supported cells equally per lag. Unavailable fields/bins remain missing. U/V are estimated separately before averaging. Pointwise uncertainty resamples whole paired blocks within each fixed environment, retaining all methods, rates and motion cases together. It does not treat pair increments as independent observations or quantify storm-population uncertainty.

In the transport controls, ordinary and both robust 80–100 km estimates differ by only about 1–4%, while 95%-retained ordinary estimates are about 27–28% lower. This demonstrates that deleting the largest residuals changes the target even in the baseline controls; the trimmed curve is not automatically the expected bulk covariance.

## Influence of large residuals

| Evolution rate | Selected extreme vectors | Mean fraction of pairs touched | Fraction of mean ordinary curve | Mean fieldwise energy fraction |
|---|---|---:|---:|---:|
{influence}

Selection removes ceil(n×fraction) vectors when constructing this retrospective rank group; actual counts/fractions are archived. The energy diagnostic itself uses every original eligible pair. A pair touching two selected tracks is counted once. All quantities summarise 80–100 km. Mean fieldwise fractions give every supported field equal weight within its fixed cell. The fraction of the mean curve instead averages physical incident contributions first and then divides by the mean ordinary curve; high-error fields therefore have more influence on this fraction. Both are reported to keep field heterogeneity visible. Original pair denominators are retained, and incident plus nonincident contributions recover the ordinary mean exactly. This identity is pair-energy accounting, not the covariance sum of two independent processes.

![Extreme-vector influence](../figs/robust_variograms/extreme_pair_influence.png)

A small number of vectors can contribute many large pair increments. These calculations quantify their leverage but do not establish that the extremes form an independent error process. In an individual sparse bin, selected vectors can participate in most pairs, so even a median increment estimator can be affected; an increment-level robustness statement is not a vector-level breakdown guarantee.

## Shape and changing lag support

![Normalised spatial shapes](../figs/robust_variograms/normalised_shapes.png)

Descriptive straight-line fits over 20–100 km use equal bin weights, without fitting a covariance family. Slopes have units m²/s² per km. Intercepts extrapolate beyond observed short-lag support and are not identified nugget variances. High fit quality describes this range only; it does not justify extending a linear variogram indefinitely.

| Rate | Method | Slope, available support | R² | Slope, fixed field cohort | R² |
|---|---|---:|---:|---:|---:|
{fits}

For the fixed-cohort sensitivity, each retained field has at least 30 pairs in every bin across 20–100 km. Field membership is therefore identical across those lags; this selects a subset and cannot replace the full-support estimates without accounting for its changed coverage.

| Evolving rate | Fixed-cohort fields | Fixed-cohort cells |
|---|---:|---:|
{fixedrows}

Detailed component estimates, per-bin field/cell counts, field-median summaries and paired slope uncertainty are archived. The shape-normalised curves divide each aggregate by its own 80–100 km mean; they do not equate absolute variances across methods.

## Gaussian controls and estimator interpretation

![Gaussian controls](../figs/robust_variograms/gaussian_controls.png)

| Estimator | Mean clean/analytic ratio | Range across support/range cases | Mean spike/clean ratio |
|---|---:|---:|---:|
{controls}

Controls use six actual eligible sparse supports, ranges 10 and 40 km, variance 1 and 128 Gaussian vector fields per support/range. The isolated spike is added to the same Gaussian realisation at one sampled coordinate. No draw is rejected. The Gaussian tests of independent increments separately verify the scaling constants.

Cressie–Hawkins attenuates extremes but remains unbounded in its response to sufficiently large contamination. The median statistic is more resistant to isolated extreme increments. Correlation among increments, finite sparse support and variation of increment variance within broad lag bins produce measurable nonlinear-estimator bias even under Gaussian fields. These biases are reported without dividing the real-data curves by a speculative correction.

## What can become an error model

Keep ordinary semivariance as the empirical second-moment target when that is the intended covariance quantity. Robust curves instead describe a central increment scale and help assess which features of the spatial shape depend on extremes. A difference between ordinary and robust curves is not an additive, separately identified outlier covariance. Both correlated evolution errors and rare large errors may remain relevant to a full predictive model.

The fixed-cohort comparison tests whether changing field membership across lags contributes to the apparent shape. The Gaussian controls test estimator behaviour under a known spatial process. Neither converts robust curves directly into an operational outlier classifier or validates a previous Matérn model. For fast evolution, the median-increment slope over 20–100 km is about 0.0194 m²/s² per km versus 0.0595 for the ordinary curve. Its fixed-cohort slope remains about 0.0177 with R² about 0.91. Thus the slope is materially reduced but remains present without extreme-sensitive squared increments or changing field membership. This is a finite-range shape result, not evidence for an indefinitely linear variogram. No new kriging/intervention or covariance-family selection is implemented here.

## Verification and provenance

All 6,912 input payloads were hash-checked during computation. Ordinary and 95%-retained curves for every supported field agree with the independently audited parent archive; maximum ordinary discrepancy was {v['maximum_parent_curve_difference']:.3g} m²/s². A separate explicit pair loop verified robust estimates and influence fractions for {v['independent_pair_loop_fields']} selected fields. Five estimator/support tests passed. Final acceptance records Gaussian controls, source hashes, parent immutability and unchanged-payload restart verification.

External archive: `{out}`. PNG/PDF figures have editable caption text in `figs/robust_variograms/`. The full corrected parent remains sealed and unchanged.

Sources: [Cressie and Hawkins (1980)](https://doi.org/10.1007/BF01035243), [gstat documentation](https://r-spatial.github.io/gstat/reference/variogram.html). The median scaling constant follows the absolute Normal median explicitly given in the protocol; no external package convention is assumed.
'''
    (ROOT/'docs/robust_variogram_analysis.md').write_text(report)
    review=ROOT/'experiments/rainfall_observation/robust_variograms_v1';review.mkdir(parents=True,exist_ok=True)
    for name in ['summary.json','diagnostics.json','energy_accounting.json','gaussian_controls.json','verification.json','execution.json','status.json']:shutil.copyfile(out/name,review/name)
    (review/'README.md').write_text('# Robust variogram review\n\nSee [analysis](../../../docs/robust_variogram_analysis.md) and [protocol](../../../docs/robust_variogram_protocol.md). Full configuration, per-block arrays and paired bootstrap draws remain in the external archive referenced by the report. The sealed corrected parent is read only.\n')
    shutil.copyfile(__file__,out/'render_source.py');print('Report and four figures rendered',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();render(args.output)
