#!/usr/bin/env python
"""Independent readback and full corrected E2/E5 analysis."""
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


from concurrent.futures import ProcessPoolExecutor,as_completed
from collections import defaultdict
import time
from psteps_advect.e2_numerics import paired_budget,variogram_budget




def e5_field(arrays):
    use=arrays['gaussian8_eligible'];ix=np.flatnonzero(use)
    residual=arrays['velocity_m_s'][use]-arrays['predictions'][3,use]
    norms=np.linalg.norm(residual,axis=1)
    keep=ix[np.argsort(norms,kind='stable')[:len(ix)-(len(ix)+19)//20]]
    variance=arrays['interval_velocity'][:,arrays['truth_valid']].var(axis=1)
    result=dict(n_eligible=len(ix),retained_indices=keep,truth_component_variance=variance,populations={})
    for name,indices in [('ordinary',ix),('retained95',keep)]:
        t=arrays['predictions'][0,indices];p=arrays['predictions'][3,indices];y=arrays['velocity_m_s'][indices]
        if len(indices)<20:
            result['populations'][name]=dict(supported=False,n=len(indices));continue
        budget=paired_budget(t,p,y)
        physical=np.array([budget[k] for k in ['mse_e','mse_d','mse_r','cross_dr']]);normal=physical/variance
        np.testing.assert_allclose(normal[0],normal[1:].sum(axis=0),rtol=1e-11,atol=1e-11)
        curves,counts=variogram_budget(arrays['xy'][indices],t,p,y)
        norms=np.linalg.norm(y-p,axis=1);median=float(np.median(norms));grid=np.geomspace(.1,100.,121)
        exceed=lambda v: (len(v)-np.searchsorted(np.sort(v),grid,side='right'))/len(v)
        result['populations'][name]=dict(supported=True,n=len(indices),total=vector_stats(y-t),residual=vector_stats(y-p),
            budget=budget,normalized_component_budget=normal,curves=curves,pair_counts=counts,
            residual_exceedance=exceed(norms),median_scaled_exceedance=exceed(norms/median) if median>0 else None)
    return result


def audit(output,workers):
    c=json.loads((output/'experiment.json').read_text())
    parts=[[j for j in c['jobs'] if j['environment']==e] for e in range(6)]
    reports=[];pending=set(range(6));running={}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        while pending or running:
            for i in list(pending):
                if len(running)>=workers:break
                if all((output/'blocks'/f'{j["block_id"]}.json').exists() for j in parts[i]):
                    running[pool.submit(verify_partition,(str(output),i,parts[i]))]=i;pending.remove(i)
            done=[future for future in running if future.done()]
            for future in done:
                part,report=future.result();reports.append(report);del running[future]
                print(f'Verified environment {part}: {report["e2_pairs"]} E2 + {report["e5_pairs"]} E5',flush=True)
            if (output/'failure.json').exists():raise RuntimeError('Generation failure marker; audit cannot complete')
            if pending or running:time.sleep(5)
    report=dict(passed=True,direction='t0 -> t-5, direct backward truth without sign reversal')
    for k in ['e2_pairs','e5_pairs','observation_checks','native_lk_reruns','full_13_update_evolution_rechecks','qa_rejections','legacy_initial_raw_equal_nonreplacement']:
        report[k]=sum(r[k] for r in reports)
    for k in ['maximum_renderer_readback_error','maximum_direct_truth_difference']:report[k]=max(r[k] for r in reports)
    assert report['e2_pairs']==1728 and report['e5_pairs']==6912
    report.update(experiment_sha256=checksum(output/'experiment.json'),source_sha256=checksum(__file__),all_masks_qa_packing_scores_checked=True,
        derived_analysis='Ordinary and residual-ranked 95% retained populations; physical and truth-normalized signed budgets; variograms; absolute and median-scaled exceedance',
        parts={f'{i:02d}_records.json':checksum(output/'verification_parts'/f'{i:02d}_records.json') for i in range(6)})
    write(output/'verification.json',report);shutil.copyfile(__file__,output/'verification_source.py')
    return report


def records(output):
    verification=json.loads((output/'verification.json').read_text());result=[]
    for name,expected in verification['parts'].items():
        path=output/'verification_parts'/name;assert checksum(path)==expected;result.extend(json.loads(path.read_text()))
    return result
def verify_partition(arguments):
    output,part,jobs=arguments;output=Path(output);cv2.setNumThreads(1)
    recheck_evolution=True
    c=json.loads((output/'experiment.json').read_text());state=json.loads((output/'execution.json').read_text())
    assert checksum(output/'experiment.json')==state['config_sha256']
    for path,expected in state['sources'].items():assert checksum(Path(path))==expected
    for path,expected in c['parents_sha256'].items():assert checksum(Path(path))==expected
    for name,expected in state['field_sources'].items():assert checksum(output/name)==expected
    assert c['tracking_direction']=='backward' and c['detected_time_minutes']==0 and c['tracked_to_minutes']==-5
    c['jobs']=jobs
    for path,expected in json.loads((output/'main_sources.json').read_text()).items():assert checksum(Path(path))==expected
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
                expected_eligible=(~arrays['outlier_mask'])&arrays['endpoint_valid']&arrays['boundary_valid']&np.isfinite(arrays['predictions']).all(axis=(0,2))
                expected_h8=(~arrays['outlier_mask'])&arrays['endpoint_valid']&arrays['boundary_valid']&np.isfinite(arrays['predictions'][[0,3]]).all(axis=(0,2))
                np.testing.assert_array_equal(expected_eligible,arrays['eligible']);np.testing.assert_array_equal(expected_h8,arrays['gaussian8_eligible'])
                record['split']=job['split']
                if experiment=='e5':record['analysis']=e5_field(arrays)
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
                assert sha256(field.tobytes()).hexdigest()==generation['sequences'][job['block_id']+'_b2.7_a0.75_median']['updates'][step-1]['internal_sha256']
                history=[nxt,previous]
                if step==12:np.testing.assert_array_equal(field,before)
            np.testing.assert_array_equal(field,after);sequence_checks+=1
    assert len(records)==len(jobs)*45
    report=dict(passed=True,e2_pairs=sum(r['experiment']=='e2' for r in records),e5_pairs=sum(r['experiment']=='e5' for r in records),
        direction='t0 -> t-5, backward references without sign reversal',observation_checks=packing_checks,
        native_lk_reruns=native_reruns,full_13_update_evolution_rechecks=sequence_checks,qa_rejections=rejected_attempts,
        maximum_renderer_readback_error=max_renderer_difference,maximum_direct_truth_difference=max_direct_truth_difference,
        legacy_initial_raw_equal_nonreplacement=sum(v is True for v in legacy_equal),
        source_payload_masks_qa_packing_scores_verified=True)
    write(output/'verification_parts'/f'{part:02d}.json',report)
    write(output/'verification_parts'/f'{part:02d}_records.json',records)
    return part,report


def e2_analysis(output):
    from psteps_advect import e2_analysis as analysis
    c=json.loads((output/'experiment.json').read_text());v=json.loads((output/'verification.json').read_text())
    folder=output/'e2_analysis';folder.mkdir(exist_ok=True)
    target=folder/'pairs'
    if not target.exists():target.symlink_to(output/'pairs/e2',target_is_directory=True)
    parent=json.loads((output/'parent_e2_experiment.json').read_text());parent['sources']['environments']=c['environments']
    parent.update(corrected_observation_archive=str(output),corrected_config_sha256=checksum(output/'experiment.json'),
        user_fidelity_review=c['user_fidelity_review'])
    path=folder/'experiment.json'
    if path.exists():assert json.loads(path.read_text())==parent
    else:write(path,parent)
    for name,split in [('verification_development.json','development'),('verification.json',None)]:
        count=sum(j['split']==split for j in c['jobs'])*9 if split else 1728
        write(folder/name,dict(passed=v['passed'],pairs=count,experiment_sha256=checksum(path),full_readback_verification_sha256=checksum(output/'verification.json')))
    if not (folder/'analysis/development_model.json').exists():analysis.fit(folder)
    # Freeze the development model before any full-run transfer summaries are produced.
    if not (folder/'analysis/summary.json').exists():analysis.report(folder,calibration_bootstraps=1000)
    return json.loads((folder/'analysis/summary.json').read_text())


def e5_summary(output):
    c=json.loads((output/'experiment.json').read_text());all_records=records(output)
    fields=[r for r in all_records if r['experiment']=='e5'];blocks=sorted({r['block_id'] for r in fields})
    assert len(fields)==6912 and len(blocks)==192
    rng=np.random.default_rng(2026120101)
    draws=np.column_stack([rng.choice([i for i,b in enumerate(blocks) if b.startswith(f'e{e}_')],(1000,32)) for e in range(6)])
    def average(rows,pop,selector):
        # Equal fields within each fixed environment/motion cell, then equal supported cells.
        cells=defaultdict(list)
        for r in rows:
            score=r['analysis']['populations'][pop]
            if score['supported']:cells[(r['environment'],r['beta'],r['amplitude'])].append(np.asarray(selector(score),float))
        if not cells:return None,0,0
        return np.nanmean([np.nanmean(values,axis=0) for values in cells.values()],axis=0),sum(map(len,cells.values())),len(cells)
    def band(block_values):
        values=np.asarray(block_values,float);n=np.isfinite(values).sum(axis=0)
        if not np.isfinite(values).any():return None
        boot=np.nanmean(np.nanmean(values[draws].reshape(1000,6,32,*values.shape[1:]),axis=2),axis=1)
        mean=np.nanmean(np.nanmean(values.reshape(6,32,*values.shape[1:]),axis=1),axis=0)
        return dict(mean=mean,lower=np.nanquantile(boot,.025,axis=0),upper=np.nanquantile(boot,.975,axis=0),supported_blocks=n,blocks_per_environment=np.isfinite(values.reshape(6,32,*values.shape[1:])).sum(axis=1))
    lookup={(r['block_id'],r['rate'],r['condition'],r['beta'],r['amplitude']):r for r in fields}
    result=[];conditions=[];curves=[];contrasts=[]
    for pop in ['ordinary','retained95']:
        for rate in c['rates']:
            for condition in ['transport','evolving']:
                group=[r for r in fields if r['rate']==rate and r['condition']==condition]
                mse,n,cells=average(group,pop,lambda q:q['total']['vector_mse'])
                if mse is None:continue
                res,_,_=average(group,pop,lambda q:q['residual']['vector_mse'])
                probs,_,_=average(group,pop,lambda q:[q['total'][k] for k in ['p_gt2','p_gt5','p_gt10']])
                resprobs,_,_=average(group,pop,lambda q:[q['residual'][k] for k in ['p_gt2','p_gt5','p_gt10']])
                var,_,_=average(group,pop,lambda q:q['total']['variance']);resvar,_,_=average(group,pop,lambda q:q['residual']['variance'])
                budget,_,_=average(group,pop,lambda q:q['normalized_component_budget'])
                supported=[r for r in group if r['analysis']['populations'][pop]['supported']]
                blockvalues=[]
                for b in blocks:
                    rows=[r['analysis']['populations'][pop] for r in group if r['block_id']==b and r['analysis']['populations'][pop]['supported']]
                    # Preserve an incomplete six-motion block as missing in paired block inference.
                    blockvalues.append(np.mean([[q['total']['vector_mse'],q['residual']['p_gt5'],q['residual']['p_gt10']] for q in rows],axis=0) if len(rows)==6 else [np.nan]*3)
                result.append(dict(population=pop,rate=rate,condition=condition,fields=len(group),supported_fields=n,supported_cells=cells,
                    vector_rmse=float(np.sqrt(mse)),residual_vector_rmse=float(np.sqrt(res)),total_probabilities=probs,residual_probabilities=resprobs,
                    total_component_variance=var,residual_component_variance=resvar,normalized_component_budget=budget,
                    median_field_vector_rmse=float(np.median([r['analysis']['populations'][pop]['total']['vector_rmse'] for r in supported])),
                    complete_motion_block_inference=band(blockvalues)))
                for e in range(6):
                    for beta in c['e5_betas']:
                        for amp in c['e5_amplitudes']:
                            rows=[r for r in group if (r['environment'],r['beta'],r['amplitude'])==(e,beta,amp)]
                            valid=[r['analysis']['populations'][pop] for r in rows if r['analysis']['populations'][pop]['supported']]
                            conditions.append(dict(population=pop,rate=rate,condition=condition,environment=e,beta=beta,amplitude=amp,fields=len(rows),supported_fields=len(valid),
                                mean_vector_mse=float(np.mean([q['total']['vector_mse'] for q in valid])) if valid else None,
                                mean_residual_variance=np.mean([q['residual']['variance'] for q in valid],axis=0) if valid else None))
                for mode in ['residual_exceedance','median_scaled_exceedance']:
                    matrix=[]
                    for b in blocks:
                        rows=[r['analysis']['populations'][pop] for r in group if r['block_id']==b and r['analysis']['populations'][pop]['supported']]
                        matrix.append(np.mean([q[mode] for q in rows],axis=0) if len(rows)==6 and all(q[mode] is not None for q in rows) else np.full(121,np.nan))
                    curves.append(dict(population=pop,rate=rate,condition=condition,mode=mode,band=band(matrix),thresholds=np.geomspace(.1,100.,121)))
            delta=[]
            for b in blocks:
                row=[]
                for beta in c['e5_betas']:
                    for amp in c['e5_amplitudes']:
                        cases=[lookup[(b,rate,condition,beta,amp)]['analysis']['populations'][pop] for condition in ['transport','evolving']]
                        if all(q['supported'] for q in cases):row.append(cases[1]['total']['vector_mse']-cases[0]['total']['vector_mse'])
                delta.append(np.mean(row) if len(row)==6 else np.nan)
            contrasts.append(dict(population=pop,rate=rate,paired_evolving_minus_transport_vector_mse=band(delta)))
    initial=[]
    for job in c['jobs']:
        cp=json.loads((output/'blocks'/f'{job["block_id"]}.json').read_text());q=cp['generation']
        initial.append(dict(block_id=job['block_id'],environment=job['environment'],spectral_tolerance_met=q['generator_tolerance'],rainfall=q['initial_rainfall'],attempts=len(cp['attempt_log'])))
    summary=dict(rows=result,conditions=conditions,paired_contrasts=contrasts,initial_fields=initial,
        weighting='Equal fields within fixed environment/beta/amplitude cells, then equal supported cells. Bootstrap resamples 32 blocks within each environment and keeps all six motion cases paired; incomplete motion blocks are excluded from block inference and counted.',
        population='Ordinary is Gaussian8-eligible with at least 20 vectors. Retained95 removes ceil(n/20) largest Gaussian8 residual norms within field, then requires 20; sensitivity analysis only, never a replacement error model.',
        errors='Total is LK minus unfiltered backward truth; residual is LK minus Gaussian8-filtered backward truth. Vector RMSE uses U/V squared sum, distinct from old component RMSE.',
        fidelity_review=c['user_fidelity_review'],direction='Detection t0 -> tracking t-5',blocks=192,pairs=6912,experiment_sha256=checksum(output/'experiment.json'))
    write(output/'e5_summary.json',summary);write(output/'e5_exceedance.json',curves)
    # Common-support spatial diagnostics retain per-field variogram budgets; no new covariance family is fitted.
    spatial=[]
    from psteps_advect.spatial_structure import EDGES
    for pop in ['ordinary','retained95']:
        for rate in c['rates']:
            for condition in ['transport','evolving']:
                group=[r for r in fields if r['rate']==rate and r['condition']==condition]
                mean,_,_=average(group,pop,lambda q:q['curves']['r'])
                counts=np.sum([np.asarray(r['analysis']['populations'][pop]['pair_counts'])>=30 for r in group if r['analysis']['populations'][pop]['supported']],axis=0)
                spatial.append(dict(population=pop,rate=rate,condition=condition,residual_component_variogram=mean,fields_with_30_pairs_per_bin=counts))
    write(output/'e5_spatial_summary.json',dict(bin_edges_km=EDGES,rows=spatial,note='Sparse accepted support, physical residual semivariograms, NaN bins remain unavailable; no regular-grid substitution or new Matern fit.'))
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['audit','e2','e5']);parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    if args.action=='audit':value=audit(args.archive,args.workers)
    elif args.action=='e2':value=e2_analysis(args.archive)
    else:value=e5_summary(args.archive)
    print(json.dumps({'complete':True,'action':args.action}),flush=True)


if __name__=='__main__':main()
