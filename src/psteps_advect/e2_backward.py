"""E2 backward LK: rerun extraction on frozen images; use the saved pullback map."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import resource
import shutil
import time

import cv2
import numpy as np
from pysteps import extrapolation
from pysteps_param.advection.sparse import extract_sparse_vectors, prepare_lk_images
from pysteps_param_bom_cases.event_lk import support_at

from .cases_io import atomic_json
from .e2_sources import ROOT, checksum, serial, software
from .e2_numerics import predictions, sample, paired_budget, variogram_budget
from .spatial_structure import EDGES
from .provenance import ensure_writable

INPUT_ARRAYS = ['before_dbr','after_dbr','backward_displacement','prescribed_velocity','raw_generator_dbr']


def backward_truth(before, after, backward, pixel_metres=1000., seconds=300.):
    """Destination-indexed velocity toward the earlier source; no inverse solve.

    The recorded map is meaningful for image comparison only where the renderer
    samples available source rainfall. Keep that domain mask distinct from an
    LK endpoint mask and from complete Gaussian-kernel support.
    """
    before,after,backward=[np.asarray(a,float) for a in (before,after,backward)]
    if before.shape!=after.shape or backward.shape!=(2,*after.shape):
        raise ValueError('Incompatible image/map shapes')
    if seconds<=0 or pixel_metres<=0:
        raise ValueError('Physical interval and spacing must be positive')
    yy,xx=np.indices(after.shape)
    coordinates=np.stack([xx,yy])+backward
    ny,nx=after.shape
    valid=(np.isfinite(after)&np.isfinite(backward).all(axis=0)&
           (coordinates[0]>=0)&(coordinates[0]<=nx-1)&(coordinates[1]>=0)&(coordinates[1]<=ny-1))
    source=coordinates.reshape(2,-1).T
    source_valid=support_at(np.isfinite(before),source).reshape(after.shape)
    valid &= source_valid
    truth=backward*(pixel_metres/seconds)
    truth[:,~valid]=np.nan
    return truth,valid,coordinates


def endpoint_clearance(valid, xy):
    """Euclidean pixels to outermost pixel centres or nearest missing pixel centre.

    Query missing centres at the fractional LK endpoint itself, avoiding a
    rounded-coordinate or interpolated-distance approximation. Dry rain is valid.
    """
    from scipy.spatial import cKDTree
    xy=np.asarray(xy,float)
    ny,nx=valid.shape
    distance=np.min(np.column_stack([xy[:,0],nx-1-xy[:,0],xy[:,1],ny-1-xy[:,1]]),axis=1)
    rows,cols=np.nonzero(~valid)
    finite=np.isfinite(xy).all(axis=1)
    distance[~finite]=-np.inf
    if len(rows) and finite.any():
        nearest=cKDTree(np.column_stack([cols,rows])).query(xy[finite])[0]
        distance[finite]=np.minimum(distance[finite],nearest)
    return distance


def measure(before, after, backward, settings, pixel_metres=1000., seconds=300.):
    """Detect, track and classify anew on [transported image, original image]."""
    truth,valid,coordinates=backward_truth(before,after,backward,pixel_metres,seconds)
    started=time.monotonic()
    sparse=extract_sparse_vectors(np.stack([after,before]),parameters=settings)
    tracking_seconds=time.monotonic()-started
    xy=sparse.xy.astype(float); y=sparse.uv.astype(float)*(pixel_metres/seconds)
    first_valid=np.isfinite(after); second_valid=np.isfinite(before)
    endpoint=support_at(first_valid,xy)&support_at(second_valid,xy+sparse.uv)
    radius=int(settings['lk_kwargs']['winsize'][0])//2
    base_patch=support_at(first_valid,xy,radius)&support_at(second_valid,xy+sparse.uv,radius)
    prepared=prepare_lk_images(np.stack([after,before]),parameters=settings)
    preserved=bool(prepared and np.all(np.ma.getmaskarray(prepared[0])[~first_valid]))
    if not preserved:
        raise ValueError('The transported-image missing mask was lost in LK preparation')
    started=time.monotonic(); pred=predictions(truth,xy)
    accepted=~sparse.outlier_mask
    unbuffered=accepted&endpoint&np.isfinite(pred).all(axis=(0,2))
    h8_unbuffered=accepted&endpoint&np.isfinite(pred[[0,3]]).all(axis=(0,2))
    clearance=np.column_stack([endpoint_clearance(first_valid,xy),
                               endpoint_clearance(second_valid,xy+sparse.uv)])
    boundary_valid=(clearance*(pixel_metres/1000.)>=10.).all(axis=1)
    eligible=unbuffered&boundary_valid
    h8=h8_unbuffered&boundary_valid
    # A separate evaluation of the unmasked saved map checks sampling/sign/units.
    direct=sample(backward,xy)*(pixel_metres/seconds)
    direct[~support_at(valid,xy)]=np.nan
    error=abs(pred[0]-direct)
    max_error=float(np.max(error[np.isfinite(error)],initial=0.))
    if max_error>1e-10:
        raise ValueError('Sampled backward truth differs from the saved renderer map')
    dense=truth[:,valid]
    record=dict(tracking_direction='backward',truth_reference='saved_destination_to_source_displacement',
        status='scorable' if eligible.sum()>=20 else 'insufficient_common_support',
        counts={**sparse.counts,'common_eligible':int(eligible.sum()),'gaussian8_eligible':int(h8.sum()),
                'endpoint_valid':int(endpoint.sum()),'base_patch_valid':int(base_patch.sum()),
                'common_unbuffered':int(unbuffered.sum()),'gaussian8_unbuffered':int(h8_unbuffered.sum()),
                'boundary_valid':int((accepted&endpoint&boundary_valid).sum()),
                'common_removed_by_boundary':int((unbuffered&~boundary_valid).sum()),
                'gaussian8_removed_by_boundary':int((h8_unbuffered&~boundary_valid).sum()),
                'detected_on_missing_pixels':int((~support_at(first_valid,sparse.detected_xy)).sum())},
        mean_truth_m_s=dense.mean(axis=1),variance_truth_m2_s2=dense.var(axis=1),
        sampled_truth_variance_m2_s2=pred[0,eligible].var(axis=0) if eligible.any() else None,
        truth_valid_pixels=int(valid.sum()),unavailable_source_pixels=int((~valid).sum()),
        inverse_solver_used=False,inverse_ambiguity_check='not_applicable_to_destination_to_source_reference',
        sampled_vs_direct_truth_max_m_s=max_error,missing_mask_preserved=preserved,
        finite_image_fractions=[float(first_valid.mean()),float(second_valid.mean())],
        displacement_quantiles_pixels=np.quantile(np.linalg.norm(backward[:,valid],axis=0),[.5,.9,.95,.99,1.]),
        timings=dict(tracking=tracking_seconds,filtering=time.monotonic()-started))
    if eligible.sum()>=20:
        record['gaussian8_budget']=paired_budget(pred[0,eligible],pred[3,eligible],y[eligible])
        curves,count=variogram_budget(xy[eligible],pred[0,eligible],pred[3,eligible],y[eligible])
    else:
        curves,count={},np.zeros(len(EDGES)-1,int)
    if h8.sum()>=20:
        record['gaussian8_only_budget']=paired_budget(pred[0,h8],pred[3,h8],y[h8])
    arrays=dict(interval_velocity=truth,truth_valid=valid,source_coordinates=coordinates,
        finite_before=second_valid,finite_after=first_valid,
        tracking_first_valid=first_valid,tracking_second_valid=second_valid,
        xy=xy,velocity_m_s=y,tracked_uv_pixels=sparse.uv,detected_xy=sparse.detected_xy,
        outlier_mask=sparse.outlier_mask,endpoint_valid=endpoint,base_patch_valid=base_patch,
        eligible=eligible,gaussian8_eligible=h8,boundary_valid=boundary_valid,
        endpoint_clearance_pixels=clearance,unbuffered_eligible=unbuffered,gaussian8_unbuffered=h8_unbuffered,predictions=pred,direct_sparse_truth=direct,pair_counts=count,
        **{'gamma_'+k:v for k,v in curves.items()})
    return arrays,serial(record)


def publish(output,key,arrays,record):
    path=Path(output)/'pairs'/f'{key}.npz';path.parent.mkdir(exist_ok=True)
    temporary=path.with_suffix('.tmp')
    with temporary.open('wb') as handle:
        np.savez_compressed(handle,**arrays)
    temporary.replace(path)
    record={**record,'payload_sha256':checksum(path)}
    atomic_json(path.with_suffix('.json'),serial(record))
    return serial(record)


def prepare(output,parent):
    """Freeze a replay of all 72 pilot image pairs, not a new random experiment."""
    output,parent=Path(output),Path(parent).resolve();ensure_writable(output)
    if output.exists():
        raise ValueError('Backward pilot requires a new archive')
    c=json.loads((parent/'experiment.json').read_text())
    v=json.loads((parent/'verification.json').read_text())
    if c['stage']!='pilot' or not v['passed']:
        raise ValueError('A completed, audited development-pilot image bank is required')
    current=software()
    if current['packages']!=c['software']['packages']:
        raise ValueError('Dependency versions differ from the original pilot')
    # Tracking/generation dependencies must still match, while paper experiment
    # code deliberately changes for the revised direction and direct reference.
    for path,expected in c['software']['sources'].items():
        if not Path(path).is_relative_to(ROOT) and checksum(path)!=expected:
            raise ValueError(f'Original pilot dependency changed: {path}')
    inputs=[]
    for job in c['jobs']:
        for beta in c['betas']:
            for amp in c['amplitudes']:
                key=f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
                path=parent/'pairs'/f'{key}.npz';meta=path.with_suffix('.json')
                record=json.loads(meta.read_text())
                if checksum(path)!=record['payload_sha256']:
                    raise ValueError('Parent pilot payload changed')
                inputs.append(dict(key=key,path=str(path),sha256=record['payload_sha256'],
                                   record_sha256=checksum(meta),job=job,beta=beta,amplitude=amp))
    if len(inputs)!=72 or len(c['jobs'])!=12:
        raise ValueError('Expected the complete 72-pair, 12-block original pilot')
    output.mkdir(parents=True)
    manifest={**c,'schema':2,'tracking_direction':'backward',
        'truth_reference':'saved backward displacement at destination locations, metres/300s, no sign reversal',
        'inverse_solver_used':False,'truth_tolerance_pixels':None,'truth_maximum_updates':None,
        'truth_boundary':'Original transported image and mapped earlier-source support must both be available',
        'parent':dict(path=str(parent),experiment_sha256=checksum(parent/'experiment.json'),verification_sha256=checksum(parent/'verification.json')),
        'inputs':inputs,'software':current,'protocol_sha256':checksum(ROOT/'docs/e2_gaussian_response_protocol.md'),
        'replay':'Original rain, motion, raw images and backward maps copied exactly; all backward LK feature detection/tracking/outlier decisions recalculated. Same 12 blocks; no new independent replicates.',
        'tracking_image_order':['after_dbr','before_dbr'],
        'rainfall_metadata_reference':'Realized rainfall descriptors refer to the unchanged original first rainfall image; tracking now begins with the transported image.',
        'time_zone':'UTC','widths':[4.,6.,8.,10.,12.],
        'calibration_widths':[4.,6.,8.,10.,12.],'interior_margin_pixels':10,
        'boundary_rule':dict(minimum_km=10.,endpoints='both',metric='Euclidean to outermost image pixel centres and nearest NaN pixel centre',enforced=True)}
    atomic_json(output/'experiment.json',serial(manifest))
    shutil.copyfile(ROOT/'docs/e2_gaussian_response_protocol.md',output/'frozen_protocol.md')
    folder=output/'software';folder.mkdir()
    for i,path in enumerate(current['sources']):
        shutil.copyfile(path,folder/f'{i:02d}_{Path(path).name}')
    return manifest


def one_pair(arguments):
    from .e2_experiment import checkpoint
    output,c,source=arguments;output=Path(output);started=time.monotonic();cv2.setNumThreads(1)
    previous=checkpoint(output,source['key'])
    if previous is not None:
        return previous
    path=Path(source['path'])
    if checksum(path)!=source['sha256'] or checksum(path.with_suffix('.json'))!=source['record_sha256']:
        raise ValueError('Frozen parent inputs changed')
    old=json.loads(path.with_suffix('.json').read_text())
    with np.load(path,allow_pickle=False) as z:
        inputs={k:z[k].copy() for k in INPUT_ARRAYS}
    arrays,record=measure(inputs['before_dbr'],inputs['after_dbr'],inputs['backward_displacement'],
                           c['sources']['lk_parameters'],c['pixel_metres'],c['interval_seconds'])
    record.update(key=source['key'],job=source['job'],beta=source['beta'],amplitude=source['amplitude'],
        parent_payload_sha256=source['sha256'],rainfall=old['rainfall'],
        forward_parent_counts=old['counts'],elapsed_seconds=time.monotonic()-started,
        worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return publish(output,source['key'],{**inputs,**arrays},record)


def validate(output):
    from .e2_experiment import validate as common_validate
    c=common_validate(output)
    if c.get('tracking_direction')!='backward' or c.get('inverse_solver_used') is not False:
        raise ValueError('This archive is not a direct-reference backward pilot')
    parent=c['parent']
    if checksum(Path(parent['path'])/'experiment.json')!=parent['experiment_sha256']:
        raise ValueError('Parent experiment changed')
    if checksum(Path(parent['path'])/'verification.json')!=parent['verification_sha256']:
        raise ValueError('Parent verification changed')
    return c


def run(output,workers=4):
    from .e2_experiment import exclusive
    output=Path(output);ensure_writable(output)
    with exclusive(output/'.lock'):
        c=validate(output);started=time.monotonic();rows=[]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures=[pool.submit(one_pair,(str(output),c,source)) for source in c['inputs']]
            for f in as_completed(futures):
                rows.append(f.result())
                if len(rows)%12==0:
                    print(f'Backward E2 pilot: {len(rows)}/72 pairs retracked',flush=True)
        atomic_json(output/'execution.json',dict(pairs=len(rows),independent_blocks=12,workers=workers,
            elapsed_seconds=time.monotonic()-started,tracking_direction='backward',images_regenerated=False))
    return rows


def direction_controls(settings):
    """Native reverse LK on known zero/constant shifts; verify reference signs."""
    from scipy.ndimage import gaussian_filter
    rng=np.random.default_rng(2026112611);before=gaussian_filter(rng.normal(size=(250,250)),1.5)
    before=5.+2.*before/before.std();cv2.setNumThreads(1);rows=[]
    yy,xx=np.indices(before.shape)
    for u,v in [(0.,0.),(2.,0.),(-2.,0.),(0.,2.),(0.,-2.)]:
        flow=np.broadcast_to(np.array([u,v])[:,None,None],(2,250,250)).copy()
        after,backward=extrapolation.get_method('semilagrangian')(before,flow,1,outval=np.nan,return_displacement=True)
        truth,valid,_=backward_truth(before,after[0],backward)
        np.testing.assert_allclose(truth[:,valid],np.broadcast_to(np.array([-u,-v])[:,None]/.3,truth[:,valid].shape),atol=1e-12)
        sparse=extract_sparse_vectors(np.stack([after[0],before]),parameters=settings)
        xy=sparse.xy;good=(~sparse.outlier_mask)&support_at(valid,xy)&(xy.min(axis=1)>40)&(xy.max(axis=1)<209)
        if good.sum()<20:
            raise ValueError('Insufficient control LK observations')
        rmse=float(np.sqrt(np.mean((sparse.uv[good]+[u,v])**2)))
        if rmse>.05:
            raise ValueError(f'Reverse LK translation control failed: {rmse} pixels')
        rows.append(dict(forward_shift_pixels=[u,v],reference_backward_shift_pixels=[-u,-v],
                         lk_count=int(good.sum()),reverse_lk_rmse_pixels=rmse))
    return dict(passed=True,controls=rows,maximum_lk_rmse_pixels=max(r['reverse_lk_rmse_pixels'] for r in rows))


def audit(output):
    """Readback every direct reference/input; independently repeat six LK calls."""
    from .e2_experiment import checkpoint
    output=Path(output);c=validate(output);cv2.setNumThreads(1);maximum=0.;checks=[]
    for i,source in enumerate(c['inputs']):
        r=checkpoint(output,source['key'])
        if r is None:
            raise ValueError('Backward pilot is incomplete')
        if checksum(source['path'])!=source['sha256']:
            raise ValueError('Parent payload changed')
        with np.load(source['path']) as parent,np.load(output/'pairs'/f'{source["key"]}.npz') as z:
            for name in INPUT_ARRAYS:
                if not np.array_equal(parent[name],z[name],equal_nan=True):
                    raise ValueError(f'Original input changed: {name}')
            b=parent['backward_displacement'];yy,xx=np.indices((250,250));xygrid=np.stack([xx,yy])+b
            bounds=(xygrid[0]>=0)&(xygrid[0]<=249)&(xygrid[1]>=0)&(xygrid[1]<=249)
            expected=bounds&np.isfinite(parent['after_dbr'])&np.isfinite(b).all(axis=0)
            from scipy.ndimage import map_coordinates
            reconstructed=map_coordinates(parent['before_dbr'],[xygrid[1],xygrid[0]],
                                           order=1,mode='constant',cval=np.nan,prefilter=False)
            assert np.array_equal(np.isfinite(reconstructed),np.isfinite(parent['after_dbr']))
            assert np.max(abs(reconstructed[expected]-parent['after_dbr'][expected]),initial=0)<1e-10
            assert np.array_equal(z['truth_valid'],expected)
            error=float(np.max(abs(z['interval_velocity'][:,expected]-b[:,expected]*1000./300.),initial=0))
            assert error<1e-12;maximum=max(maximum,error)
            assert np.isnan(z['interval_velocity'][:,~expected]).all()
            assert not np.any(z['eligible']&z['outlier_mask'])
            # Independent brute-force nearest-NaN check at every tracked endpoint.
            distances=[]
            for valid_image,points in [(z['finite_after'],z['xy']),
                                       (z['finite_before'],z['xy']+z['tracked_uv_pixels'])]:
                missing=np.argwhere(~valid_image)[:,::-1]
                edge=np.min(np.column_stack([points,249-points]),axis=1)
                nearest=np.array([np.min(np.linalg.norm(missing-q,axis=1),initial=np.inf) for q in points])
                distances.append(np.minimum(edge,nearest))
            independent=np.column_stack(distances)
            np.testing.assert_allclose(z['endpoint_clearance_pixels'],independent,atol=1e-12)
            expected_buffer=(independent*c['pixel_metres']/1000.>=10.).all(axis=1)
            assert np.array_equal(z['boundary_valid'],expected_buffer)
            assert np.array_equal(z['eligible'],z['unbuffered_eligible']&expected_buffer)
            assert np.array_equal(z['gaussian8_eligible'],z['gaussian8_unbuffered']&expected_buffer)
            for mask in ['eligible','gaussian8_eligible']:
                use=z[mask]
                if use.sum()>=20:
                    paired_budget(z['predictions'][0,use],z['predictions'][3,use],z['velocity_m_s'][use])
                    variogram_budget(z['xy'][use],z['predictions'][0,use],z['predictions'][3,use],z['velocity_m_s'][use])
            if i in [0,5,25,38,52,71]:
                fresh=extract_sparse_vectors(np.stack([parent['after_dbr'],parent['before_dbr']]),parameters=c['sources']['lk_parameters'])
                for name,actual in [('detected_xy',fresh.detected_xy),('xy',fresh.xy),('tracked_uv_pixels',fresh.uv),('outlier_mask',fresh.outlier_mask)]:
                    assert np.array_equal(z[name],actual)
                checks.append(dict(key=source['key'],all_lk_stages_match=True))
    first=c['inputs'][0];old=checkpoint(output,first['key'])['payload_sha256'];one_pair((str(output),c,first))
    assert checkpoint(output,first['key'])['payload_sha256']==old
    from .e2_verification import controls
    from .e2_acceptance import real_support_controls
    control=direction_controls(c['sources']['lk_parameters']);known=real_support_controls(output)
    # Explicitly verify incompatible-source rejection without mutating this run.
    import tempfile
    with tempfile.TemporaryDirectory() as temp:
        temp=Path(temp);altered={**c,'inventory_sha256':'incompatible'}
        atomic_json(temp/'experiment.json',altered)
        try:
            validate(temp)
        except ValueError as exc:
            assert 'inventory' in str(exc).lower()
        else:
            raise AssertionError('Incompatible source was accepted')
    report=dict(passed=True,pairs=72,parent_arrays_exactly_preserved=True,full_grid_truth_maximum_error_m_s=maximum,
        inverse_solver_used=False,independent_lk_rechecks=checks,immutable_resume=True,incompatible_source_rejected=True,
        directions=control,filter_and_budget_controls=controls(),actual_support_control_count=known['controls'],
        actual_support_controls_passed=known['passed'],zero_truth_at_missing_pixels=False,
        verification_source_sha256=checksum(__file__))
    atomic_json(output/'verification.json',serial(report));return report


def report(output):
    from collections import defaultdict
    output=Path(output)
    if 'inputs' in json.loads((output/'experiment.json').read_text()):
        c=validate(output)
        keys=[s['key'] for s in c['inputs']]
    else:
        from .e2_experiment import validate as validate_fresh
        c=validate_fresh(output)
        keys=[f'e{j["environment"]}_m{j["block"]:03d}_b{b:.1f}_a{a:.2f}'
              for j in c['jobs'] for b in c['betas'] for a in c['amplitudes']]
    verification=json.loads((output/'verification.json').read_text())
    rows=[json.loads((output/'pairs'/f'{key}.json').read_text()) for key in keys]
    groups=defaultdict(list)
    for r in rows:
        groups[(r['job']['environment'],r['beta'],r['amplitude'])].append(r)
    support=[]
    for (e,b,a),members in sorted(groups.items()):
        support.append(dict(environment=e,beta=b,amplitude=a,pairs=len(members),
            common_scorable=sum(r['counts']['common_eligible']>=20 for r in members),
            h8_scorable=sum(r['counts']['gaussian8_eligible']>=20 for r in members),
            common_counts=[r['counts']['common_eligible'] for r in sorted(members,key=lambda r:r['job']['block'])]))
    maximum=max(r['displacement_quantiles_pixels'][-1] for r in rows);margin=10
    numeric=bool(verification['passed'] and all(r['missing_mask_preserved'] for r in rows))
    supported=sum(r['counts']['common_eligible']>=20 for r in rows)
    h8_supported=sum(r['counts']['gaussian8_eligible']>=20 for r in rows)
    review=[]
    if any(r['common_scorable']<3 for r in support):
        review.append('Some conditions have fewer than 3/4 common-support pilot members. Revisit paired-comparator support before main freeze; this is a pilot warning, not a formal main-power test.')

    result=dict(complete=len(rows)==len(keys),pairs=len(rows),independent_blocks=len(c['jobs']),tracking_direction='backward',
        numerical_checks_passed=numeric,truth_reference_checks_passed=numeric,
        renderer_unique_map_check='not_required_for_direct_backward_reference',inverse_solver_used=False,
        inverse_ambiguity_resolved_for_estimand=True,images_and_motion_reused=bool(c.get("inputs")),
        accepted_for_main=numeric and not review,support_review_required=bool(review),blocking_findings=review,
        common_scorable_pairs=supported,scorable_pairs=supported,h8_scorable_pairs=h8_supported,
        common_eligible_quantiles=np.quantile([r['counts']['common_eligible'] for r in rows],[0,.25,.5,.75,1.]),
        h8_eligible_quantiles=np.quantile([r['counts']['gaussian8_eligible'] for r in rows],[0,.25,.5,.75,1.]),
        maximum_displacement_pixels=maximum,interior_margin_pixels=margin,condition_support=support,
        boundary_rule=c['boundary_rule'],comparison_widths_km=c['widths'],
        common_vectors_removed_by_boundary=sum(r['counts']['common_removed_by_boundary'] for r in rows),
        gaussian8_vectors_removed_by_boundary=sum(r['counts']['gaussian8_removed_by_boundary'] for r in rows),
        unbuffered_common_scorable_pairs=sum(r['counts']['common_unbuffered']>=20 for r in rows),
        unbuffered_h8_scorable_pairs=sum(r['counts']['gaussian8_unbuffered']>=20 for r in rows),
        mean_rainfall_targets_unchanged=True,tracking_features_recalculated=True,
        maximum_reference_sampling_difference_m_s=max(r['sampled_vs_direct_truth_max_m_s'] for r in rows),
        median_gaussian8_residual_mse_common=np.median([r['gaussian8_budget']['mse_r'] for r in rows if 'gaussian8_budget' in r],axis=0),
        median_gaussian8_residual_mse_h8_only=np.median([r['gaussian8_only_budget']['mse_r'] for r in rows if 'gaussian8_only_budget' in r],axis=0),
        mean_seconds_per_pair=float(np.mean([r['elapsed_seconds'] for r in rows])),
        total_bytes=sum(p.stat().st_size for p in (output/'pairs').glob('*')),
        verification_sha256=checksum(output/'verification.json'),parent=c.get('parent'),
        rainfall_placement=c.get('rainfall_placement'),
        interpretation='Development pilot only, separate from main seed namespaces. Centring and clipping metadata retained when enabled. No inversion, artificial zero motion truth or transfer scoring. Support policies remain separate.')
    atomic_json(output/'pilot_report.json',serial(result));return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=['prepare','run','audit','report'])
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--parent',type=Path)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if args.command=='prepare':
        if args.parent is None:
            parser.error('prepare requires --parent')
        value=prepare(args.output,args.parent)
    elif args.command=='run':
        value=run(args.output,args.workers)
    elif args.command=='audit':
        value=audit(args.output)
    else:
        value=report(args.output)
    print(json.dumps(serial(value),indent=2))


if __name__=='__main__':
    main()
