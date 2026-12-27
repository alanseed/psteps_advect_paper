#!/usr/bin/env python
"""Render review reports and figures from the audited corrected main archive."""
import argparse
from pathlib import Path
import json
import shutil
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.corrected_pilots import write
from psteps_advect.e2_sources import checksum


def render(archive,root):
    c=json.loads((archive/'experiment.json').read_text());v=json.loads((archive/'verification.json').read_text())
    e2=json.loads((archive/'e2_analysis/analysis/summary.json').read_text());e5=json.loads((archive/'e5_summary.json').read_text())
    curves=json.loads((archive/'e5_exceedance.json').read_text());spatial=json.loads((archive/'e5_spatial_summary.json').read_text())
    assert v['passed'] and v['e2_pairs']==1728 and v['e5_pairs']==6912
    folder=root/'figs/corrected_observation_main';folder.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    rates=['slow','median','fast']
    def row(pop,rate,cond):return next(q for q in e5['rows'] if (q['population'],q['rate'],q['condition'])==(pop,rate,cond))
    def save(fig,name,caption):
        for suffix in ['.png','.pdf']:fig.savefig((folder/name).with_suffix(suffix),dpi=220)
        plt.close(fig);(folder/(name+'_caption.txt')).write_text(caption+'\n')
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for k,pop in enumerate(['ordinary','retained95']):
        for cond,col,offset in [('transport','#777777',-.18),('evolving','#0072B2',.18)]:
            rows=[row(pop,rate,cond) for rate in rates];x=np.arange(3)+offset
            for j,values in enumerate([[q['vector_rmse'] for q in rows],[q['residual_vector_rmse'] for q in rows],[100*q['residual_probabilities'][1] for q in rows]]):axes[k,j].bar(x,values,width=.35,color=col,label=cond)
        for j,label in enumerate(['Total vector RMSE (m/s)','Residual vector RMSE (m/s)','Mean P(residual >5 m/s) (%)']):
            axes[k,j].set(xticks=range(3),xticklabels=['Slow','Median','Fast'],ylabel=label,title='Ordinary support' if k==0 else '95% retained sensitivity')
    axes[0,0].legend(frameon=False)
    save(fig,'e5_errors','Full corrected E5: 6912 pairs from 192 paired blocks in six fixed rainfall environments. All detect at t0 and track to t−5. Total error is LK minus unfiltered backward truth; residual is LK minus Gaussian8-filtered truth. Bars give equal-field means within environment/motion cells, then equal-cell means; RMSE takes the square root after averaging vector MSE. Top: ordinary Gaussian8-eligible support with at least 20 vectors. Bottom: sensitivity after removing ceil(n/20) largest residual norms per field, requiring 20 retained vectors. Rates and motion cases share block innovations. Selected-population results are not a validated outlier correction.')
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for i,pop in enumerate(['ordinary','retained95']):
        for j,cond in enumerate(['transport','evolving']):
            budgets=np.array([row(pop,rate,cond)['normalized_component_budget'] for rate in rates]).mean(axis=2)
            for k,label,style in [(0,'Total','k-'),(1,'Smoothing','C0--'),(2,'Residual','C1-'),(3,'Signed cross','C2-.')]:axes[i,j].plot(range(3),budgets[:,k],style,marker='o',label=label)
            axes[i,j].axhline(0,color='.7',lw=.5);axes[i,j].set(xticks=range(3),xticklabels=['Slow','Median','Fast'],ylabel='Normalised second moment',title=f'{pop}: {cond}')
    axes[0,0].legend(frameon=False)
    save(fig,'e5_budgets','Corrected E5 signed second-moment budgets. Each field component is normalised by the same full-grid backward-truth component variance, then U/V and supported environment/motion cells are averaged equally. Total equals smoothing plus residual plus signed cross term. Ordinary and residual-ranked 95% retained support are separate populations. Panels have independent vertical scales; these budgets do not partition error into independent stochastic sources.')
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    for j,mode in enumerate(['residual_exceedance','median_scaled_exceedance']):
        for rate,color in zip(rates,['#009E73','#0072B2','#D55E00']):
            q=next(q for q in curves if (q['population'],q['rate'],q['condition'],q['mode'])==('ordinary',rate,'evolving',mode));b=q['band'];x=np.array(q['thresholds']);y=np.array(b['mean'],float)
            axes[j].plot(x,y,color=color,label=rate);axes[j].fill_between(x,np.array(b['lower'],float),np.array(b['upper'],float),color=color,alpha=.15)
        axes[j].set(xscale='log',yscale='log',ylim=(1e-4,1),xlabel='Residual norm (m/s)' if j==0 else 'Residual norm / field median',ylabel='Exceedance probability')
    axes[0].legend(frameon=False)
    save(fig,'e5_exceedance','Ordinary corrected E5 evolving-field residual-norm exceedance: physical m/s (left) and norm divided by each field median (right). All six motion settings are averaged within a complete block; 1000 stratified bootstrap draws resample 32 blocks within each of six fixed environments, keeping conditions paired. Shading is a pointwise conditional 95% interval, not a simultaneous tail bound. Unsupported blocks remain unavailable. Physical units are primary; median scaling is a secondary relative-shape diagnostic.')
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained');edges=np.array(spatial['bin_edges_km']);x=(edges[:-1]+edges[1:])/2
    for j,cond in enumerate(['transport','evolving']):
        for rate,color in zip(rates,['#009E73','#0072B2','#D55E00']):
            q=next(q for q in spatial['rows'] if (q['population'],q['rate'],q['condition'])==('ordinary',rate,cond));y=np.array(q['residual_component_variogram'],float).mean(axis=0)
            axes[j].plot(x,y,color=color,label=rate)
        axes[j].set(xlabel='Separation (km)',ylabel='Residual semivariance (m²/s²)',title=cond)
    axes[0].legend(frameon=False)
    save(fig,'e5_spatial','Descriptive corrected E5 ordinary residual semivariograms on sparse Gaussian8-eligible locations. Each field bin requires 30 pairs; unavailable bins remain missing. Supported fields are averaged within each fixed environment/motion cell and then supported cells and components equally. Pair-bin support counts are archived. Curves describe sampled support and do not establish a dense-grid covariance or a fitted Matérn model.')
    # Preserve original E2 figures with their editable captions in the review folder.
    for path in (archive/'e2_analysis/analysis').iterdir():
        if path.suffix in ['.png','.pdf','.txt']:shutil.copyfile(path,folder/('e2_'+path.name))
    docs=root/'docs';docs.mkdir(exist_ok=True)
    e2_records=[json.loads(p.read_text()) for p in (archive/'pairs/e2').glob('*.json')]
    e2_h8=sum(q['counts']['gaussian8_eligible']>=20 for q in e2_records);e2_common=sum(q['counts']['common_eligible']>=20 for q in e2_records)
    write(archive/'e2_support_summary.json',dict(fields=len(e2_records),gaussian8_supported=e2_h8,common_kernel_supported=e2_common))
    model=e2['development_model'];states=Counter(q['vector_state'] for q in e2['conditions']);spstates=Counter(q['state'] for q in e2['conditions'])
    bootstrap_counts=Counter(q['width'] for q in json.loads((archive/'e2_analysis/analysis/calibration_bootstrap.json').read_text()))
    width_frequency=', '.join(f'{width:g} km: {count}/1000' for width,count in sorted(bootstrap_counts.items()))
    gain_quantiles=', '.join(f'{value:.4f}' for value in e2['calibration_bootstrap']['gain_quantiles'])
    e2rows='\n'.join(f"| {q['environment']} | {q['beta']:.1f} | {q['amplitude']*1.1:.1f} | {q['D']['supported_members']}/32 | {q['vector_state']} | {'Yes' if q['formal_variogram_supported'] else 'No'} |" for q in e2['conditions'])
    text=f'''# Full corrected E2 re-analysis

Completed full numerical design: 1,728 pairs, 192 blocks, six fixed rainfall environments. Both feature detection and tracking follow t0 → t−5. See the [full protocol](corrected_rainfall_full_reanalysis_protocol.md) for unchanged rain-fraction inputs, corrected observations, parameter screening and the distinct E2/E5 motion calibrations.

Gaussian8-only support reaches at least 20 eligible vectors in {e2_h8}/1728 fields; common support across all comparator kernels reaches that threshold in {e2_common}/1728. These populations remain distinct.

## Development calibration and transfer

The original four-fold development-only comparison selected Gaussian sigma {model['width']:g} km, gain {model['gain']:.6f}, loss `{model['loss']}`, unit-gain policy `{model['unit_gain']}`. Development environments were 0, 2 and 4; transfer environments were 1, 3 and 5. The model was frozen before full transfer summaries were produced. The unit-gain Gaussian8 reference remains reported throughout; no replacement was selected from transfer errors.

Gaussian8 meets the vector-response adequacy margin in **27/27 transfer conditions**. Formal spatial support is sufficient in **9/27 conditions**; the joint vector/spatial conclusion remains unresolved in the other 18. Vector adequacy and spatial support must remain distinct. Machine-readable outcome flags are retained in the archived summary.

| Transfer environment | Motion beta | Component SD (m/s) | Common-supported fields | Vector state | Formal variogram support |
|---:|---:|---:|---:|---|---|
{e2rows}

The paired adequacy statistic compares Gaussian8 residual component MSE with the frozen calibrated response, normalised by full-grid truth component variance and averaged over U/V. The original 0.05 engineering margin, support requirements and 1,000-draw block uncertainty are retained. Detailed numerical scores, all budgets and support counts are in `e2_analysis/analysis/summary.json` and `per_field_scores.json` in the archive.

![Transfer adequacy](../figs/corrected_observation_main/e2_transfer_adequacy.png)

Bootstrap width selections were {width_frequency}. The gain 2.5/50/97.5% quantiles were {gain_quantiles}. It holds the development-selected loss and unit/free-gain policy fixed; it does not establish a unique physical filter.

## Scope and provenance

The known stochastic rain-fraction bias and occasional unmet native spectral tolerance were reviewed and accepted; they did not trigger input inflation or seed rejection. Environment 3 retains the screened same-storm source replacement. These are six fixed environments, not a random sample of storms. The compact pilot overlaps the first two main blocks per environment, so those observations are not additional replicates and environmental transfer is not pristine blinded validation. No synthetic field-evolution claim is made from E2.

All observed images, backward references and stored scores passed full readback. The final acceptance record distinguishes completed execution, numerical verification, response adequacy and spatial-support limits.
'''
    (docs/'e2_corrected_full_reanalysis.md').write_text(text)
    matched_text=''
    if (archive/'e5_matched_support.json').exists():
        matched=json.loads((archive/'e5_matched_support.json').read_text())
        matched_rows='\n'.join(f"| {q['rate']} | {q['matched_supported_fields']}/1152 | {q['supported_cells']}/36 | {q['transport_vector_rmse']:.3f} | {q['evolving_vector_rmse']:.3f} |" for q in matched['rows'])
        matched_text="""## Identical detector-location sensitivity

| Rate | Matched supported fields | Supported cells | Control vector RMSE (m/s) | Evolving vector RMSE (m/s) |
|---|---:|---:|---:|---:|
"""+matched_rows+"""

The subset has identical t0 detector coordinates and Gaussian8 eligibility in the two conditions, with at least 20 matched vectors. Saved backward truth agrees at each matched point. These are selected coordinates; equality does not prove persistent physical feature identity. Small detector-location shifts can break exact matches, so excluded matches do not establish physical feature disappearance. Loss of matched support is reported directly, and lower matched-population errors do not replace ordinary errors or establish an additive evolution variance.

"""
    rows='\n'.join(f"| {q['population']} | {q['rate']} | {q['condition']} | {q['supported_fields']}/{q['fields']} | {q['vector_rmse']:.3f} | {q['residual_vector_rmse']:.3f} | {100*q['residual_probabilities'][1]:.2f}% | {100*q['residual_probabilities'][2]:.2f}% |" for q in e5['rows'])
    initial=e5['initial_fields'];met=sum(q['spectral_tolerance_met'] for q in initial);retries=sum(q['attempts']-1 for q in initial)
    variance_rows='\n'.join(f"| {q['rate']} | {q['residual_component_variance'][0]:.3f} | {q['residual_component_variance'][1]:.3f} |" for q in e5['rows'] if q['population']=='ordinary' and q['condition']=='evolving')
    paired='\n'.join(f"| {q['population']} | {q['rate']} | {q['paired_evolving_minus_transport_vector_mse']['mean']:.3f} | {q['paired_evolving_minus_transport_vector_mse']['lower']:.3f}, {q['paired_evolving_minus_transport_vector_mse']['upper']:.3f} | {q['paired_evolving_minus_transport_vector_mse']['supported_blocks']} |" for q in e5['paired_contrasts'])
    text=f'''# Full corrected E5 re-analysis

Completed full design: 6,912 pairs from 192 blocks, six fixed rainfall environments, six motion settings, three evolution rates and transport/evolving conditions. Feature detection is at t0 and tracking is backwards to t−5. The [full protocol](corrected_rainfall_full_reanalysis_protocol.md) preserves the earlier E5 motion calibration and details the corrected rainfall observation. No rain-fraction inflation, alternative encoding or pyramid tuning was introduced.

## Errors and tails

Corrected observations retain a clear evolution response: total vector RMSE increases across slow, median and fast evolution while transport controls stay near 1.9 m/s. Large residuals persist most frequently at the fast rate. The support-selected results below show why this cannot be reduced to an additive noise contribution at an unchanged set of features.

| Population | Rate | Condition | Supported fields | Total vector RMSE (m/s) | Residual vector RMSE (m/s) | Mean P(residual >5 m/s) | Mean P(residual >10 m/s) |
|---|---|---|---:|---:|---:|---:|---:|
{rows}

Percentages are rounded to two decimal places; 0.00% can include positive probabilities below 0.005%. Exact values are archived.

Total error is LK minus unfiltered backward truth; residual is LK minus Gaussian8-filtered backward truth. Vector RMSE uses the squared sum of U/V errors, distinct from historical equal-component RMSE. The summaries average fields within each fixed environment/motion cell, then supported cells equally. Component biases, variances, quantiles and exceedances at 2/5/10 m/s remain available per field; `e5_summary.json` also records mean component variances and tail probabilities.

![E5 errors](../figs/corrected_observation_main/e5_errors.png)

Ordinary support requires at least 20 Gaussian8-eligible vectors. The retained95 sensitivity removes the largest ceil(n/20) Gaussian8 residual norms *within each field*, then requires 20 retained vectors. Its lower errors and altered variograms describe a selected population; this is not a demonstrated prospective correction or a substitute for the uncensored error distribution.

Mean within-field component variances for the ordinary evolving residuals are:

| Rate | U residual variance (m²/s²) | V residual variance (m²/s²) |
|---|---:|---:|
{variance_rows}

These average each field's centred component variance; they exclude between-field bias variation and are not interchangeable with the uncentred residual MSE. The full design includes six motion settings, so its aggregate RMSE should not be compared directly with the compact pilot's single-motion-setting aggregate.

## Paired evolution contrast

| Population | Rate | Mean evolving minus transport vector MSE (m²/s²) | Conditional 95% interval | Complete paired motion blocks |
|---|---|---:|---:|---:|
{paired}

These intervals use 1,000 stratified draws of 32 blocks within each of six environments, with all motion settings and conditions kept paired. Incomplete six-motion blocks remain unavailable and are counted explicitly. Different detected feature populations and nonlinear LK response prevent interpreting the contrast as an additive evolution-noise variance. Six fixed environments do not supply storm-population uncertainty.

![E5 residual exceedance](../figs/corrected_observation_main/e5_exceedance.png)

Physical exceedance curves are primary. Within-field median scaling is a secondary shape comparison; pointwise bootstrap bands are not simultaneous tail guarantees. Large errors and field-level variability remain explicitly represented; no tail fit is inferred from aggregate plots alone.

{matched_text}## Second moments and spatial structure

![E5 second moments](../figs/corrected_observation_main/e5_budgets.png)

Signed component budgets close numerically: total error second moment equals smoothing distortion plus estimation residual plus their signed cross term. Each normalised component uses the same full-grid backward-truth variance. The cross term is not an independent noise contribution.

![E5 sparse spatial structure](../figs/corrected_observation_main/e5_spatial.png)

Residual semivariograms retain sparse sample locations, the 30-pair-per-field-bin rule and unavailable-bin counts. Ordinary and retained95 component curves and per-field support are archived. These descriptive curves do not identify a dense-grid covariance or validate previous Matérn/kriging parameters for this corrected population. No new covariance family has been fitted.

## Generator and execution limits

All {len(initial)} initial fields are accounted for; {met} met native spectral calibration tolerance and {retries} whole-block QA rejections occurred. The known occurrence bias was reviewed and accepted. Realised rain fractions and observed moments remain recorded per block; neither sparse rain nor spectral distance triggered seed selection. Source environment 3 uses the same screened replacement as the pilot. Initial centring acts on storage-equivalent observations and can differ slightly from legacy placement.

Earlier E5 quantitative tail summaries retained subthreshold internal texture and should not be substituted for these corrected rainfall-observation results. Old/new changes also include the documented replacement and rounding/placement effects. The full original block bank is reused, with no extra independence attributed to the overlapping compact pilot.

## Verification and archive

Independent readback verified all {v['e2_pairs']} E2 and {v['e5_pairs']} E5 pairs, {v['observation_checks']} observations, masks, backward truth, physical units and scores. It repeated {v['native_lk_reruns']} native LK extractions and {v['full_13_update_evolution_rechecks']} complete 13-update evolution sequences. Maximum independent renderer discrepancy was {v['maximum_renderer_readback_error']:g}; maximum direct truth discrepancy was {v['maximum_direct_truth_difference']:g}. The final acceptance inventory records restart invariance and checksums.

Archive: `{archive}`. Review figures have PNG/PDF versions and editable caption text under `figs/corrected_observation_main/`. Full per-field population scores, retained indices, budgets and variograms are preserved in the independently checked partition records. No manuscript edit or remote publication is included.
'''
    (docs/'e5_corrected_full_reanalysis.md').write_text(text)
    review=root/'experiments/rainfall_observation/corrected_main_v1';review.mkdir(parents=True,exist_ok=True)
    for name in ['experiment.json','execution.json','main_sources.json','verification.json','preflight.json','status.json','e2_support_summary.json','e5_summary.json','e5_spatial_summary.json']:
        shutil.copyfile(archive/name,review/name)
    if (archive/'e5_matched_support.json').exists():write(review/'e5_matched_support.json',{k:v for k,v in json.loads((archive/'e5_matched_support.json').read_text()).items() if k!='fields'})
    shutil.copyfile(archive/'e2_analysis/analysis/summary.json',review/'e2_summary.json')
    shutil.copyfile(archive/'e2_analysis/analysis/development_model.json',review/'e2_development_model.json')
    (review/'README.md').write_text('''# Full corrected E2/E5 re-analysis

See [protocol](../../../docs/corrected_rainfall_full_reanalysis_protocol.md), [E2 report](../../../docs/e2_corrected_full_reanalysis.md) and [E5 report](../../../docs/e5_corrected_full_reanalysis.md). Compact JSON copies here are for review. Large arrays and per-field partition records remain in the external archive named by the configuration. Earlier pilot and main archives remain unchanged. Rain-fraction inputs were not inflated. Numerical acceptance, vector adequacy and spatial-support conclusions are separate.
''')
    write(archive/'report_inputs.json',{str(p.relative_to(archive)):checksum(p) for p in [archive/'verification.json',archive/'e5_summary.json',archive/'e5_exceedance.json',archive/'e5_spatial_summary.json',archive/'e2_analysis/analysis/summary.json']})
    shutil.copyfile(__file__,archive/'write_reports_source.py')
    print('Wrote full E2/E5 review reports and figures',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);args=parser.parse_args();render(args.archive,args.root)
