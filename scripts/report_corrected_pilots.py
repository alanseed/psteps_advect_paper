#!/usr/bin/env python
"""Readback, summaries and figures for corrected backward E2/E5 pilots."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil

import bson
import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param import gen_calibrated_stoch_field
from pysteps_param.steps_params import StepsParameters

from psteps_advect.e2_sources import checksum
from psteps_advect.e2_numerics import METHODS
from psteps_advect.corrected_pilots import load_e5,write,vector_stats


def clearance(valid,xy):
    ny,nx=valid.shape
    values=np.min(np.column_stack([xy[:,0],nx-1-xy[:,0],xy[:,1],ny-1-xy[:,1]]),axis=1)
    missing=np.column_stack(np.nonzero(~valid)[::-1])
    if len(missing) and len(xy):values=np.minimum(values,cKDTree(missing).query(xy)[0])
    return values


def verify(output,recheck_evolution=True):
    c=json.loads((output/'experiment.json').read_text());state=json.loads((output/'execution.json').read_text())
    assert checksum(output/'experiment.json')==state['config_sha256']
    for path,expected in state['sources'].items():assert checksum(Path(path))==expected
    for path,expected in c['parents_sha256'].items():assert checksum(Path(path))==expected
    for name,expected in state['field_sources'].items():assert checksum(output/name)==expected
    assert c['tracking_direction']=='backward' and c['detected_time_minutes']==0 and c['tracked_to_minutes']==-5
    records=[];native_reruns=0;sequence_checks=0;packing_checks=0;rejected_attempts=0
    legacy_equal=[];max_renderer_difference=0.;max_direct_truth_difference=0.
    for job in c['jobs']:
        cp=json.loads((output/'blocks'/f'{job["block_id"]}.json').read_text())
        for name,expected in cp['files'].items():assert checksum(output/name)==expected
        rejected_attempts+=sum(a['status']=='rejected' for a in cp['attempt_log'])
        legacy_equal.append(cp['generation']['initial_raw_equal_to_legacy'])
        for experiment in ['e2','e5']:
            for path in sorted((output/'pairs'/experiment).glob(job['block_id']+'_*.npz')):
                record=json.loads(path.with_suffix('.json').read_text())
                assert checksum(path)==record['payload_sha256']
                assert record['tracking_direction']=='backward' and record['relative_times_minutes']==dict(detection=0,tracking_target=-5)
                with np.load(path,allow_pickle=False) as z:
                    arrays={k:z[k] for k in z.files}
                for when in ['before','after']:
                    available=np.isfinite(arrays[when+'_dbr']);native=arrays['internal_'+when+'_dbr']
                    if when=='after':np.testing.assert_array_equal(available,arrays['declared_after_available'])
                    else:assert available.all()
                    assert np.isfinite(native[available]).all()
                    # Independent output operator, QA before rounding.
                    rainfall=10**(native[available]/10);rainfall[rainfall<1.]=0
                    assert rainfall.min()>=0 and rainfall.max()<=200.
                    decoded=np.round(rainfall/.1).astype('i2').astype(float)*.1
                    np.testing.assert_array_equal(decoded,arrays['rain_'+when+'_mm_h'][available])
                    expected=np.full(len(decoded),-.1);wet=decoded>=1.;expected[wet]=10*np.log10(decoded[wet])
                    np.testing.assert_allclose(expected,arrays[when+'_dbr'][available],atol=1e-12)
                    assert np.isnan(arrays['rain_'+when+'_mm_h'][~available]).all();packing_checks+=1
                yy,xx=np.indices((250,250));back=arrays['backward_displacement']
                source=np.stack([xx,yy])+back
                valid=(source[0]>=0)&(source[0]<=249)&(source[1]>=0)&(source[1]<=249)
                np.testing.assert_array_equal(valid,arrays['declared_after_available'])
                truth=back*(1000/300);truth[:,~valid]=np.nan
                np.testing.assert_allclose(truth,arrays['interval_velocity'],atol=1e-12,equal_nan=True)
                xy=arrays['xy'];direct=np.column_stack([map_coordinates(a,[xy[:,1],xy[:,0]],order=1,prefilter=False,mode='constant',cval=np.nan) for a in truth])
                np.testing.assert_allclose(direct,arrays['predictions'][0],atol=1e-12,equal_nan=True)
                if len(xy):max_direct_truth_difference=max(max_direct_truth_difference,float(np.nanmax(abs(direct-arrays['predictions'][0]),initial=0.)))
                boundary=(np.column_stack([clearance(np.isfinite(arrays['after_dbr']),xy),clearance(np.isfinite(arrays['before_dbr']),xy+arrays['tracked_uv_pixels'])])>=10).all(axis=1)
                np.testing.assert_array_equal(boundary,arrays['boundary_valid'])
                np.testing.assert_allclose(arrays['velocity_m_s'],arrays['tracked_uv_pixels'].astype(float)*(1000/300),atol=1e-12)
                if experiment=='e2' or record['condition']=='transport':
                    rendered=map_coordinates(arrays['internal_before_dbr'],[source[1],source[0]],order=1,prefilter=False,mode='constant',cval=np.nan)
                    np.testing.assert_allclose(rendered,arrays['internal_after_dbr'],atol=1e-12,equal_nan=True)
                    max_renderer_difference=max(max_renderer_difference,float(np.nanmax(abs(rendered-arrays['internal_after_dbr']),initial=0.)))
                use=arrays['gaussian8_eligible']
                if use.any():
                    error=arrays['velocity_m_s'][use]-direct[use];r=record['scores']['gaussian8']['total']
                    np.testing.assert_allclose(np.mean(np.sum(error**2,axis=1)),r['vector_mse'],atol=1e-10)
                    np.testing.assert_allclose(error.var(axis=0),r['variance'],atol=1e-10)
                    np.testing.assert_allclose(error.mean(axis=0),r['bias'],atol=1e-12)
                    norm=np.linalg.norm(error,axis=1)
                    np.testing.assert_allclose([(norm>t).mean() for t in [2,5,10]],[r['p_gt2'],r['p_gt5'],r['p_gt10']],atol=1e-15)
                common=arrays['eligible']
                if common.any():
                    for k,name in enumerate(METHODS):np.testing.assert_allclose(np.mean((arrays['velocity_m_s'][common]-arrays['predictions'][k,common])**2),record['filter_losses'][name],atol=1e-12)
                selected=(job['block']==0 and ((experiment=='e2' and record['beta']==2.7 and abs(record['amplitude']-1)<1e-8) or
                    (experiment=='e5' and record['rate']=='median')))
                if selected:
                    fresh=extract_sparse_vectors(np.stack([arrays['after_dbr'],arrays['before_dbr']]),parameters=c['lk_parameters'])
                    np.testing.assert_array_equal(fresh.detected_xy,arrays['detected_xy']);np.testing.assert_array_equal(fresh.xy,xy)
                    np.testing.assert_array_equal(fresh.uv,arrays['tracked_uv_pixels']);np.testing.assert_array_equal(fresh.outlier_mask,arrays['outlier_mask']);native_reruns+=1
                records.append(record)
        if recheck_evolution and job['block']==0:
            g=load_e5(output,c);environment=next(e for e in c['environments'] if e['environment']==job['environment'])
            parameters=environment['rain_parameters'];generation=cp['generation']
            rng=np.random.default_rng(generation['innovation_seed']);base=StepsParameters(metadata={'audit':'independent_sequence'},**parameters)
            innovations=[gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
            path=output/'pairs/e5'/f'{job["block_id"]}_b2.7_a0.75_median_evolving.npz'
            with np.load(path) as z:seed=z['initial_observed_dbr'];motion=z['prescribed_velocity'];before=z['internal_before_dbr'];after=z['internal_after_dbr']
            band=g.filter_gaussian((250,250),7);initial=g.decomposition_fft(seed,band,compute_stats=True,normalize=True);history=[initial,initial]
            coordinates=g.shared_utils.prepare_advection_coordinates(motion*.3,2);params=g.parameters(parameters,c['rates']['median'])
            for step,innovation in enumerate(innovations,1):
                previous=history[0];field,nxt=g.advance(history,motion*.3,params,band,innovation,coordinates)
                assert sha256(field.tobytes()).hexdigest()==generation['sequences']['median']['updates'][step-1]['internal_sha256']
                history=[nxt,previous]
                if step==12:np.testing.assert_array_equal(field,before)
            np.testing.assert_array_equal(field,after);sequence_checks+=1
    assert len(records)==180
    report=dict(passed=True,e2_pairs=sum(r['experiment']=='e2' for r in records),e5_pairs=sum(r['experiment']=='e5' for r in records),
        direction='t0 -> t-5, backward references without sign reversal',observation_checks=packing_checks,
        native_lk_reruns=native_reruns,full_13_update_evolution_rechecks=sequence_checks,qa_rejections=rejected_attempts,
        maximum_renderer_readback_error=max_renderer_difference,maximum_direct_truth_difference=max_direct_truth_difference,
        legacy_initial_raw_equal_nonreplacement=sum(v is True for v in legacy_equal),
        source_payload_masks_qa_packing_scores_verified=True)
    write(output/'verification.json',report)
    return c,records,report


def summarise(output,c,records):
    e2=[]
    for beta in c['e2_betas']:
        for amplitude in c['e2_amplitudes']:
            rows=[r for r in records if r['experiment']=='e2' and r['beta']==beta and r['amplitude']==amplitude]
            supported=[r for r in rows if r['counts']['common_eligible']>=20]
            losses={m:float(np.mean([r['filter_losses'][m] for r in supported])) if supported else None for m in METHODS}
            gaussian=[m for m in METHODS if m.startswith('gaussian')]
            best=min(gaussian,key=lambda m:losses[m]) if supported else None
            e2.append(dict(beta=beta,amplitude=amplitude,component_sd_m_s=[v*amplitude for v in c['e2_sd_reference']],
                fields=len(rows),common_supported=len(supported),gaussian8_supported=sum(r['counts']['gaussian8_eligible']>=20 for r in rows),
                mean_filter_losses=losses,best_gaussian=best,gaussian8_to_best_ratio=losses['gaussian_8']/losses[best] if best else None))
    e5=[];blocks=sorted({r['block_id'] for r in records})
    rng=np.random.default_rng(2026120206)
    draws=np.column_stack([rng.choice([i for i,b in enumerate(blocks) if b.startswith(f'e{e}_')],(4000,2)) for e in range(6)])
    for rate in c['rates']:
        for condition in ['transport','evolving']:
            group=sorted([r for r in records if r['experiment']=='e5' and r['rate']==rate and r['condition']==condition],key=lambda r:r['block_id'])
            valid=[r for r in group if r['scores']['gaussian8']['total']['n']>0]
            rows=[r['scores']['gaussian8']['total'] for r in valid];res=[r['scores']['gaussian8']['residual'] for r in valid]
            e5.append(dict(rate=rate,condition=condition,fields=len(group),supported_fields=len(valid),fields_at_least20=sum(r['counts']['gaussian8_eligible']>=20 for r in group),
                mean_features=float(np.mean([r['counts']['detected'] for r in group])),mean_eligible=float(np.mean([r['n'] for r in rows])),
                mean_vector_mse=float(np.mean([r['vector_mse'] for r in rows])),vector_rmse=float(np.sqrt(np.mean([r['vector_mse'] for r in rows]))),
                median_field_rmse=float(np.median([r['vector_rmse'] for r in rows])),mean_bias=np.mean([r['bias'] for r in rows],axis=0),
                mean_component_variance=np.mean([r['variance'] for r in rows],axis=0),mean_probabilities=np.mean([[r[k] for k in ['p_gt2','p_gt5','p_gt10']] for r in rows],axis=0),
                pooled_counts=np.sum([r['counts_gt'] for r in rows],axis=0),pooled_n=sum(r['n'] for r in rows),
                residual_vector_rmse=float(np.sqrt(np.mean([r['vector_mse'] for r in res]))),
                mean_residual_component_variance=np.mean([r['variance'] for r in res],axis=0)))
    contrasts=[]
    for rate in c['rates']:
        pairs=[]
        for b in blocks:
            a=next(r for r in records if r['experiment']=='e5' and r['rate']==rate and r['condition']=='evolving' and r['block_id']==b)
            z=next(r for r in records if r['experiment']=='e5' and r['rate']==rate and r['condition']=='transport' and r['block_id']==b)
            if a['scores']['gaussian8']['total']['n'] and z['scores']['gaussian8']['total']['n']:
                pairs.append(a['scores']['gaussian8']['total']['vector_mse']-z['scores']['gaussian8']['total']['vector_mse'])
        delta=np.array(pairs)
        contrasts.append(dict(rate=rate,paired_blocks=len(delta),mean_evolving_minus_control_mse=float(delta.mean()),median_paired_change=float(np.median(delta)),
            bootstrap95=np.quantile(delta[draws].mean(axis=1),[.025,.975]) if len(delta)==12 else None,
            caveat='Actual feature populations differ between evolved/control pairs; not an additive error-noise decomposition'))
    write(output/'summary.json',dict(e2=e2,e5=e5,e5_paired_contrasts=contrasts,weighting='Equal fields within fixed environments; E5 contrasts bootstrap two blocks within each of six environments. Vector RMSE uses sum of squared U/V errors.',
        status='Compact development pilots only; no full-run acceptance, no independent covariance or filter recalibration'))
    write(output/'per_pair_metrics.json',records)
    columns=['experiment','key','environment','block','replacement_environment','beta','amplitude','rate','condition','detected','gaussian8_eligible','vector_rmse','p_gt5','rain_fraction_before','rain_fraction_after','max_rain_before','max_rain_after']
    with (output/'per_pair_metrics.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns);writer.writeheader()
        for r in records:
            t=r['scores']['gaussian8']['total']
            writer.writerow({k:r.get(k) for k in columns[:9]}|dict(detected=r['counts']['detected'],gaussian8_eligible=t['n'],vector_rmse=t['vector_rmse'],p_gt5=t['p_gt5'],
                rain_fraction_before=r['rainfall_before']['rain_fraction_full_domain'],rain_fraction_after=r['rainfall_after']['rain_fraction_full_domain'],
                max_rain_before=r['rainfall_before']['maximum_mm_h'],max_rain_after=r['rainfall_after']['maximum_mm_h']))
    return e2,e5


def plots(folder,e2,e5):
    folder.mkdir(parents=True,exist_ok=True);plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    x=np.arange(len(e2));labels=[f'{r["beta"]:.1f} / {r["component_sd_m_s"][0]:.1f}' for r in e2]
    axes[0].bar(x,[r['common_supported'] for r in e2],color='#777777',label='All kernels')
    axes[0].plot(x,[r['gaussian8_supported'] for r in e2],'o',color='#0072B2',label='Gaussian8')
    axes[0].set(xticks=x,xticklabels=labels,ylabel='Fields with at least 20 vectors',xlabel='Motion beta / component SD (m/s)',ylim=(0,13));axes[0].tick_params(axis='x',labelrotation=45);axes[0].legend(frameon=False)
    axes[1].plot(x,[r['gaussian8_to_best_ratio'] for r in e2],'o',color='#0072B2')
    axes[1].axhline(1.05,color='#999999',linestyle='--',label='5% guide')
    axes[1].set(xticks=x,xticklabels=labels,ylabel='Gaussian8 MSE / lowest Gaussian MSE',xlabel='Motion beta / component SD (m/s)');axes[1].tick_params(axis='x',labelrotation=45);axes[1].legend(frameon=False)
    save(fig,folder/'corrected_e2_pilot')
    fig,axes=plt.subplots(1,3,figsize=(12,4),layout='constrained')
    for condition,color,offset in [('transport','#777777',-.18),('evolving','#0072B2',.18)]:
        rows=[next(r for r in e5 if r['condition']==condition and r['rate']==rate) for rate in ['slow','median','fast']]
        x=np.arange(3)+offset
        axes[0].bar(x,[r['vector_rmse'] for r in rows],width=.35,color=color,label=condition)
        axes[1].bar(x,[r['median_field_rmse'] for r in rows],width=.35,color=color)
        axes[2].bar(x,[100*r['mean_probabilities'][1] for r in rows],width=.35,color=color)
    for ax,label in zip(axes,['Vector RMSE (m/s)','Median field vector RMSE (m/s)','Mean P(error >5 m/s) (%)']):ax.set(xticks=np.arange(3),xticklabels=['Slow','Median','Fast'],ylabel=label)
    axes[0].legend(frameon=False);save(fig,folder/'corrected_e5_pilot')


def extra_diagnostics(output,c,records):
    initial=[];matched=[]
    for job in c['jobs']:
        cp=json.loads((output/'blocks'/f'{job["block_id"]}.json').read_text())
        environment=next(e for e in c['environments'] if e['environment']==job['environment'])
        path=output/'pairs/e2'/f'{job["e2_inputs"][0]["key"]}.npz'
        with np.load(path) as z:
            raw=z['raw_generator_dbr'];rain=10**(raw/10);rain[rain<1.]=0.;rain=np.round(rain/.1)*.1
        old=json.loads(Path(job['e2_inputs'][0]['path']).with_suffix('.json').read_text())
        generation=cp['generation']
        initial.append(dict(block=job['block_id'],environment=job['environment'],replacement=environment['replacement'],
            input_rain_fraction=environment['rain_parameters']['rain_fraction'],unplaced_observed_rain_fraction=float((rain>=1).mean()),
            centred_observed=generation['initial_rainfall'],calibration_distance=generation['generator_distance'],calibration_tolerance=generation['generator_tolerance'],
            legacy_placement=old['placement']['shift_xy_pixels'],corrected_placement=generation['placement']['shift_xy_pixels'],
            legacy_initial_raw_equal=generation['initial_raw_equal_to_legacy']))
        for rate in c['rates']:
            arrays=[]
            for condition in ['transport','evolving']:
                path=output/'pairs/e5'/f'{job["block_id"]}_b2.7_a0.75_{rate}_{condition}.npz'
                with np.load(path) as z:arrays.append({k:z[k] for k in ['xy','velocity_m_s','predictions','gaussian8_eligible']})
            a,b=arrays;ia=np.flatnonzero(a['gaussian8_eligible']);ib=np.flatnonzero(b['gaussian8_eligible'])
            lookup={tuple(b['xy'][i]):i for i in ib}
            pairs=[(i,lookup[tuple(a['xy'][i])]) for i in ia if tuple(a['xy'][i]) in lookup]
            i,j=np.array(pairs,int).reshape(-1,2).T
            matched.append(dict(block=job['block_id'],rate=rate,n=len(i),transport=vector_stats(a['velocity_m_s'][i]-a['predictions'][0,i]),
                evolving=vector_stats(b['velocity_m_s'][j]-b['predictions'][0,j])))
    write(output/'initial_field_diagnostics.json',initial);write(output/'e5_exact_location_sensitivity.json',matched)
    write(output/'diagnostic_summary.json',dict(initial_calibration_tolerance_met=sum(r['calibration_tolerance'] for r in initial),
        initial_fields=len(initial),nonreplacement_placement_changes=sum(r['legacy_placement']!=r['corrected_placement'] for r in initial if not r['replacement']),
        matched_at_least20={rate:sum(r['n']>=20 for r in matched if r['rate']==rate) for rate in c['rates']},
        interpretation='Realised observed rain fraction differs from generator input and placement may change after storage-equivalent rounding. These are documented, never regeneration criteria.'))


def save(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=200);fig.savefig(path.with_suffix('.pdf'));plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--figures',type=Path,required=True)
    args=parser.parse_args();cv2.setNumThreads(1)
    c,records,report=verify(args.archive);e2,e5=summarise(args.archive,c,records);extra_diagnostics(args.archive,c,records);plots(args.figures,e2,e5)
    shutil.copyfile(__file__,args.archive/'report_source.py');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
