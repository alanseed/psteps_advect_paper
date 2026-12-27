"""Frozen E5 image-pair replay: five uint8 mappings, unchanged detections."""
import argparse
from collections import defaultdict
from datetime import datetime,timezone
import inspect
from importlib.metadata import version
import json
from pathlib import Path
import shutil

import cv2
import numpy as np
from scipy.spatial.distance import pdist
from pysteps.tracking.lucaskanade import track_features
from pysteps.utils.cleansing import detect_outliers
from pysteps_param.advection.sparse import prepare_lk_images,extract_sparse_vectors
from pysteps_param_bom_cases.event_lk import support_at

from .e2_backward import endpoint_clearance
from .e2_numerics import sample,smooth
from .e2_sources import checksum,serial
from .e2_experiment import exclusive
from .perimeter_experiment import save_npz
from .uint8_tracking import METHODS,FIXED_LOW_DBR,encode_pair,track_uint8

ROOT=Path(__file__).resolve().parents[2]
THRESHOLDS=[2.,5.,10.]
LAGS=[5.,15.,30.,60.,100.]


def write(path,value):path.write_text(json.dumps(serial(value),indent=2)+'\n')


def prepare(parent,output):
    config=json.loads((parent/'experiment.json').read_text())
    if not json.loads((parent/'verification.json').read_text()).get('passed',False):
        # E5 audit uses a different explicit completion key in some versions.
        audit=json.loads((parent/'verification.json').read_text())
        if not audit.get('all_checks_passed',False):
            raise ValueError(f'Parent audit status needs inspection: {list(audit)}')
    selected=[];input_minima=[];input_maxima=[]
    for environment in range(6):
        jobs=sorted([j for j in config['jobs'] if j['environment']==environment],key=lambda j:j['block'])[:2]
        if len(jobs)!=2:raise ValueError('Expected two blocks in each of six environments')
        for job in jobs:
            block=f'e{environment}_m{job["block"]:03d}'
            for rate in ['slow','median','fast']:
                for condition in ['transport','evolving']:
                    key=f'{block}_b2.7_a0.75_{rate}_{condition}'
                    path=parent/'pairs'/f'{key}.npz'
                    cp=json.loads(path.with_suffix('.json').read_text())
                    if checksum(path)!=cp['payload_sha256']:raise ValueError(f'Parent checksum mismatch: {key}')
                    with np.load(path,allow_pickle=False) as z:
                        prepared=prepare_lk_images(np.stack([z['after_dbr'],z['before_dbr']]),parameters=config['sources']['lk_parameters'])
                    input_minima.extend(float(image.min()) for image in prepared)
                    input_maxima.extend(float(image.max()) for image in prepared)
                    selected.append(dict(key=key,block=block,environment=environment,rate=rate,condition=condition,
                        path=str(path.resolve()),sha256=cp['payload_sha256'],record_sha256=checksum(path.with_suffix('.json'))))
    output.mkdir(parents=True,exist_ok=False)
    c=dict(schema=1,created_utc=datetime.now(timezone.utc).isoformat(),parent=str(parent.resolve()),
        parent_config_sha256=checksum(parent/'experiment.json'),parent_audit_sha256=checksum(parent/'verification.json'),
        inputs=selected,independent_blocks=12,images=72,tracking_runs=360,
        selection='First two block identifiers in each of six environments; beta=2.7 amplitude=.75; no LK outcome selection',
        methods=list(METHODS),fixed_lower_dbr=FIXED_LOW_DBR,fixed_upper_dbr=[20.,30.,40.],
        native_prepared_input_range=dict(minimum_dbr=min(input_minima),maximum_dbr=max(input_maxima)),
        fixed_bound_basis='Input-only audit found native negative tracking texture down to -21.31854 dBR; freeze a lower bound -25 dBR. Upper bounds 20/30/40 correspond to 100/1000/10000 mm/h. Development v1 used an inappropriate -.1 lower bound and is retained only as a texture-clipping diagnostic. No error-based bound optimisation.',
        lk_parameters=config['sources']['lk_parameters'],interval_seconds=300.,pixel_metres=1000.,
        nominal_chi30={k:5/(v*(30/250)**.81) for k,v in config['rates'].items()},
        tracking_direction='backward, [after_dbr,before_dbr]; exact frozen original detections per image pair',
        image_preparation='Native 3-pixel opening before encoding; same original masks and per-image-minimum invalid fill for every method; no core edits',
        quantisation='Truncate toward zero, native uint8 cast; fixed mappings clip explicitly before conversion, never wrap',
        eligibility='Native outlier rejection; finite interval and Gaussian8 truth; finite endpoints and >=10km endpoint clearance, matching E5 Gaussian8 support',
        populations=['pre','accepted','common_pre','common_accepted'],
        common_support='Intersection of eligible pre-filter or accepted locations across all five mappings within each image pair; never intersect different evolution/control pairs',
        failure_denominator='All frozen detected source points; no failed displacement is scored as zero error',
        error_thresholds_m_s=THRESHOLDS,lag_edges_km=LAGS,
        estimator='Physical total errors to interval truth and residuals to fixed unit-gain Gaussian8; component population variance ddof=0 and separate bias; vector-norm exceedances',
        inference='Equal-block/equal-environment means; stratified paired bootstrap of two blocks within each of six environments, same draws across methods/rates/conditions; exploratory pilot, no multiplicity correction',
        limitations='Not an independent population validation. Moderate-tail screen, not precision rare-tail estimation. E5 uses older motion moments and its native dBR evolution/transport; no new stochastic generation.')
    write(output/'experiment.json',c)
    shutil.copyfile(parent/'experiment.json',output/'parent_experiment.json')
    shutil.copyfile(parent/'verification.json',output/'parent_verification.json')
    return c


def identity(output):
    from . import uint8_tracking,e2_backward,e2_numerics,perimeter_experiment,e2_experiment,e2_sources
    from pysteps.utils.images import morph_opening
    functions=[track_features,prepare_lk_images,extract_sparse_vectors,detect_outliers,support_at,morph_opening,
               uint8_tracking,e2_backward,e2_numerics,perimeter_experiment,e2_experiment,e2_sources]
    paths=sorted({Path(inspect.getfile(f)).resolve() for f in functions}|{Path(__file__).resolve()})
    paths.append(Path(cv2._native.__file__).resolve())
    state=dict(config_sha256=checksum(output/'experiment.json'),sources={str(p):checksum(p) for p in paths},
               packages={p:version(p) for p in ['numpy','scipy','opencv-python','pysteps','pysteps-param']})
    path=output/'execution.json'
    if path.exists():
        if json.loads(path.read_text())!=state:raise ValueError('Source/config change: use a new archive')
    else:
        folder=output/'frozen_source';folder.mkdir()
        # Binary hash and package version identify OpenCV without copying its binary.
        for i,p in enumerate(paths):
            if p.suffix=='.py':shutil.copyfile(p,folder/f'{i:02d}_{p.name}')
        write(path,state)


def error_metrics(error):
    if not len(error):return dict(n=0,bias_m_s=None,variance_m2_s2=None,vector_mse=None,vector_rmse=None,
                                  norm_quantiles_m_s=None,exceed_counts=None,exceed_probabilities=None)
    if not np.isfinite(error).all():raise ValueError('Nonfinite scored error')
    norm=np.linalg.norm(error,axis=1);bias=error.mean(axis=0);variance=error.var(axis=0)
    mse=float(np.mean(norm**2))
    assert abs(mse-variance.sum()-np.sum(bias**2))<1e-9*max(1.,mse)
    counts=[int((norm>t).sum()) for t in THRESHOLDS]
    return dict(n=len(error),bias_m_s=bias,variance_m2_s2=variance,vector_mse=mse,vector_rmse=np.sqrt(mse),
        norm_quantiles_m_s=np.quantile(norm,[.5,.9,.95,.99,1.]),exceed_counts=counts,
        exceed_probabilities=[v/len(error) for v in counts])


def semivariance(xy,error):
    separation=pdist(xy);square=pdist(error,metric='sqeuclidean')*.25
    count=np.histogram(separation,LAGS)[0]
    sums=np.histogram(separation,LAGS,weights=square)[0]
    return dict(pair_counts=count,mean_component_semivariance=np.divide(sums,count,out=np.full(len(count),np.nan),where=count>0))


def replay(data,c,verify_native=True):
    settings=c['lk_parameters'];points=data['detected_xy'].astype('f4')
    images=np.stack([data['after_dbr'],data['before_dbr']])
    prepared=prepare_lk_images(images,parameters=settings)
    truth=sample(data['interval_velocity'],points)
    gaussian=sample(smooth(data['interval_velocity'],8.)[0],points)
    first=np.isfinite(data['after_dbr']);second=np.isfinite(data['before_dbr'])
    result=dict(detected_xy=points,truth_m_s=truth,gaussian8_m_s=gaussian,
                first_valid=first,second_valid=second)
    outputs={};diagnostics={}
    for method in METHODS:
        encoded,diagnostic=encode_pair(prepared,method)
        uv,success,cv_error=track_uint8(encoded,points,settings['lk_kwargs'])
        outlier=np.zeros(len(points),bool)
        if success.any():
            outlier[success]=detect_outliers(uv[success],settings['nr_std_outlier'],points[success],settings['k_outlier'],False)
        xy=points.astype(float)
        endpoint=np.zeros(len(points),bool);boundary=np.zeros(len(points),bool)
        if success.any():
            ix=np.flatnonzero(success)
            endpoint[ix]=support_at(first,xy[ix])&support_at(second,xy[ix]+uv[ix])
            boundary[ix]=(np.column_stack([endpoint_clearance(first,xy[ix]),endpoint_clearance(second,xy[ix]+uv[ix])])>=10.).all(axis=1)
        pre=success & endpoint & boundary & np.isfinite(truth).all(axis=1) & np.isfinite(gaussian).all(axis=1)
        accepted=pre & ~outlier
        velocity=uv.astype(float)*(1000/300)
        outputs[method]=dict(uv_pixels=uv,success=success,cv_error=cv_error,outlier=outlier,
            endpoint_valid=endpoint,boundary_valid=boundary,pre=pre,accepted=accepted,
            total_error_m_s=velocity-truth,residual_m_s=velocity-gaussian)
        diagnostics[method]=diagnostic
        if method=='independent':
            np.testing.assert_array_equal(points[success],data['xy'])
            np.testing.assert_array_equal(uv[success],data['tracked_uv_pixels'])
            np.testing.assert_array_equal(outlier[success],data['outlier_mask'])
            np.testing.assert_array_equal(accepted[success],data['gaussian8_eligible'])
            if verify_native:
                native_xy,native_uv=track_features(*prepared,points,**settings['lk_kwargs'])
                np.testing.assert_array_equal(native_xy,points[success]);np.testing.assert_array_equal(native_uv,uv[success])
    common_pre=np.logical_and.reduce([r['pre'] for r in outputs.values()])
    common_accepted=np.logical_and.reduce([r['accepted'] for r in outputs.values()])
    for r in outputs.values():r.update(common_pre=common_pre,common_accepted=common_accepted)
    for method,r in outputs.items():result.update({method+'__'+k:v for k,v in r.items()})
    return result,diagnostics


def pair_rows(arrays,diagnostics,source):
    rows=[]
    for method in METHODS:
        tag=method+'__'
        for population in ['pre','accepted','common_pre','common_accepted']:
            use=arrays[tag+population]
            row={k:source[k] for k in ['key','block','environment','rate','condition']}
            row.update(method=method,population=population,detected=len(use),
                tracked=int(arrays[tag+'success'].sum()),accepted_total=int((arrays[tag+'success']&~arrays[tag+'outlier']).sum()),
                eligible_pre=int(arrays[tag+'pre'].sum()),eligible_accepted=int(arrays[tag+'accepted'].sum()),
                total=error_metrics(arrays[tag+'total_error_m_s'][use]),residual=error_metrics(arrays[tag+'residual_m_s'][use]),
                scaling=diagnostics[method])
            if population=='common_pre':row['error_structure']=semivariance(arrays['detected_xy'][use],arrays[tag+'total_error_m_s'][use])
            rows.append(row)
    return rows


def run(output):
    c=json.loads((output/'experiment.json').read_text());identity(output);cv2.setNumThreads(1)
    folder=output/'pairs';folder.mkdir(exist_ok=True);rows=[]
    with exclusive(output/'coordinator.lock'):
        for i,source in enumerate(c['inputs']):
            original=Path(source['path'])
            if checksum(original)!=source['sha256'] or checksum(original.with_suffix('.json'))!=source['record_sha256']:
                raise ValueError('Frozen parent pair changed')
            path=folder/f'{source["key"]}.npz';record=path.with_suffix('.json')
            if record.exists():
                cp=json.loads(record.read_text())
                if checksum(path)!=cp['sha256']:raise ValueError('Pilot checkpoint checksum mismatch')
                rows.extend(cp['rows']);continue
            with np.load(original,allow_pickle=False) as z:data={k:z[k] for k in ['before_dbr','after_dbr','detected_xy','xy','tracked_uv_pixels','outlier_mask','gaussian8_eligible','interval_velocity']}
            arrays,diagnostics=replay(data,c)
            these=pair_rows(arrays,diagnostics,source)
            save_npz(path,arrays);write(record,dict(sha256=checksum(path),rows=these))
            rows.extend(these)
            print(f'{i+1}/72 {source["key"]}: baseline accepted={int(arrays["independent__accepted"].sum())}, common={int(arrays["independent__common_accepted"].sum())}',flush=True)
        write(output/'per_pair.json',rows)
        summarize(output,c,rows)


def summarize(output,c,rows):
    # Resample blocks within fixed rainfall environments. The same block index
    # array is used for all rates, conditions, methods and populations.
    blocks=sorted({r['block'] for r in rows});n=len(blocks)
    rng=np.random.default_rng(2026120104)
    draws=np.column_stack([rng.choice([i for i,b in enumerate(blocks) if b.startswith(f'e{e}_')],(4000,2)) for e in range(6)])
    indexed={(r['rate'],r['condition'],r['population'],r['method'],r['block']):r for r in rows}
    summary=[]
    for rate in ['slow','median','fast']:
        for condition in ['transport','evolving']:
            for population in c['populations']:
                for method in METHODS:
                    group=[indexed[rate,condition,population,method,b] for b in blocks]
                    baseline=[indexed[rate,condition,population,'independent',b] for b in blocks]
                    r=dict(rate=rate,condition=condition,population=population,method=method,blocks=n,
                        mean_detected=float(np.mean([v['detected'] for v in group])),
                        mean_tracked=float(np.mean([v['tracked'] for v in group])),
                        mean_eligible=float(np.mean([v['total']['n'] for v in group])),
                        pooled_track_count=sum(v['total']['n'] for v in group),
                        mean_clip_above_fraction=float(np.mean([d['above_fraction'] for v in group for d in v['scaling']])))
                    r['mean_clip_below_fraction']=float(np.mean([d['below_fraction'] for v in group for d in v['scaling']]))
                    for error in ['total','residual']:
                        valid=[v for v in group if v[error]['n']]
                        r[error]=dict(supported_blocks=len(valid),
                            mean_component_variance=np.mean([v[error]['variance_m2_s2'] for v in valid],axis=0).tolist(),
                            mean_bias=np.mean([v[error]['bias_m_s'] for v in valid],axis=0).tolist(),
                            vector_rmse_of_mean_mse=float(np.sqrt(np.mean([v[error]['vector_mse'] for v in valid]))),
                            median_field_rmse=float(np.median([v[error]['vector_rmse'] for v in valid])),
                            mean_exceedance_probabilities=np.mean([v[error]['exceed_probabilities'] for v in valid],axis=0).tolist(),
                            pooled_exceedance_counts=np.sum([v[error]['exceed_counts'] for v in valid],axis=0).tolist())
                        if len(valid)!=n:raise ValueError('Pilot has an unsupported block; report explicitly before aggregation')
                        delta=np.array([v[error]['vector_mse']-b[error]['vector_mse'] for v,b in zip(group,baseline)])
                        ci=np.quantile(delta[draws].mean(axis=1),[.025,.975])
                        r[error]['paired_mse_change']=float(delta.mean());r[error]['paired_mse_change_ci95']=ci.tolist()
                        # Conditional probability differences, not pooled-vector
                        # binomial intervals: blocks remain the resampling unit.
                        changes=np.array([np.array(v[error]['exceed_probabilities'])-b[error]['exceed_probabilities'] for v,b in zip(group,baseline)])
                        r[error]['paired_probability_change']=changes.mean(axis=0).tolist()
                        r[error]['paired_probability_change_ci95']=np.quantile(changes[draws].mean(axis=1),[.025,.975],axis=0).tolist()
                    summary.append(r)
    interactions=[]
    for rate in ['slow','median','fast']:
        for method in METHODS[1:]:
            for error in ['total','residual']:
                difference=[]
                for b in blocks:
                    def mse(condition,mapping):return indexed[rate,condition,'common_pre',mapping,b][error]['vector_mse']
                    difference.append((mse('evolving',method)-mse('evolving','independent'))-(mse('transport',method)-mse('transport','independent')))
                delta=np.array(difference)
                interactions.append(dict(rate=rate,method=method,error=error,mean_interaction_mse=float(delta.mean()),
                    bootstrap95=np.quantile(delta[draws].mean(axis=1),[.025,.975]).tolist()))
    write(output/'summary.json',dict(conditions=summary,evolution_interactions=interactions,
        meaning='Negative changes favour the alternative. Interaction is a difference of mapping effects, not an additive physical error partition. Common support is matched across mappings WITHIN each pair only.',
        independent_blocks=n,bootstrap_draws=4000))
    write(output/'status.json',dict(complete=True,independent_blocks=n,image_pairs=len(c['inputs']),tracking_runs=360,metric_rows=len(rows)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--parent',type=Path);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.parent,args.output)
    else:run(args.output)


if __name__=='__main__':main()
