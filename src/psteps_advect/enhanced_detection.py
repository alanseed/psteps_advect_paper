"""Experiment 2: detector-only enhancements, original-image LK tracking.

Reuse experiment 1's immutable synthetic pairs without database access.
"""
import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
from importlib.metadata import version
import inspect
import json
from pathlib import Path
import shutil

import cv2
import numpy as np
from pysteps import feature
from pysteps.tracking.lucaskanade import track_features
from pysteps.utils.cleansing import detect_outliers
from pysteps_param.advection.sparse import prepare_lk_images

from .cases_io import atomic_json
from .e2_sources import checksum, serial
from .e2_numerics import invert_map
from .e2_backward import endpoint_clearance
from .perimeter_experiment import (preprocess, perimeter_distance, at, nearest,
                                   boxes, metrics, idw, save_npz)

ROOT = Path(__file__).resolve().parents[2]


def detector_specs():
    return [dict(name='baseline',kind='dbr',threshold=1.,contrast=.1)] + [
        dict(name=f'dbr_t{t}_d{d}',kind='dbr',threshold=float(t),contrast=float(d))
        for t in [1,2,5] for d in [3,10]] + [
        dict(name=f'binary_t{t}',kind='binary',threshold=float(t)) for t in [1,2,5]]


def conditions():
    names = [s['name'] for s in detector_specs()]
    rows = [dict(name=n,sources=[n]) for n in names]
    rows += [dict(name='union_'+n,sources=['baseline',n]) for n in names[1:]]
    rows += [dict(name='union_dbr_all',sources=[n for n in names if not n.startswith('binary')]),
             dict(name='union_binary_all',sources=['baseline']+[n for n in names if n.startswith('binary')]),
             dict(name='union_all',sources=names)]
    return rows


def detection_image(rain, spec):
    if spec['kind']=='dbr': return preprocess(rain,spec['threshold'],spec['contrast'])
    image=(rain>spec['threshold']).astype(float)
    image[~np.isfinite(rain)]=np.nan
    return image


def detect(rain, spec, settings):
    image=detection_image(rain,spec)
    prepared=prepare_lk_images(np.stack([image,image]),parameters=settings)
    return np.asarray(feature.get_method(settings['fd_method'])(prepared[0],
                      **settings['fd_kwargs']),dtype=np.float32).reshape(-1,2)


def combine(detections, sources, min_distance=5., maximum=1000):
    """Keep baseline first, then each source's quality-ranked native ordering.

    Origin identifies the detector that supplied the retained coordinate;
    all raw detection lists are also saved. No cross-image quality ranking.
    """
    points=[]; origins=[]
    for source in sources:
        for point in detections[source]:
            if points and np.min(np.linalg.norm(np.asarray(points)-point,axis=1))<min_distance:
                continue
            if len(points)>=maximum: break
            points.append(point.copy()); origins.append(source)
    return np.asarray(points,dtype=np.float32).reshape(-1,2),np.asarray(origins,dtype='U24')


def track(prepared, points, settings):
    if not len(points): return np.empty((0,2)),np.empty((0,2)),np.zeros(0,bool)
    xy,uv=track_features(*prepared,points,**settings['lk_kwargs'])
    xy,uv=np.asarray(xy).reshape(-1,2),np.asarray(uv).reshape(-1,2)
    rejected=np.asarray(detect_outliers(uv,settings['nr_std_outlier'],xy,
                       settings['k_outlier'],False),bool) if len(xy) else np.zeros(0,bool)
    return xy,uv,rejected


def eligible_truth(data, xy, uv, settings):
    displacement,info=invert_map(data['backward'],xy)
    if info['failed'].any(): raise ValueError('Interior transport inversion failed')
    clearance=np.column_stack([endpoint_clearance(np.isfinite(data['before_mm_h']),xy),
        endpoint_clearance(np.isfinite(data['after_mm_h']),xy+uv),
        endpoint_clearance(np.isfinite(data['after_mm_h']),xy+displacement)])
    valid=info['converged'] & (clearance>=settings['boundary_buffer_pixels']).all(axis=1)
    return displacement,clearance,valid


def evaluation_grid(data, c):
    """Fixed original-rain grid, independent of every detector's outputs."""
    yy,xx=np.indices(data['before_mm_h'].shape)
    wet=data['before_mm_h']>1.
    candidate=np.column_stack([xx[wet],yy[wet]]).astype(float)
    displacement,info=invert_map(data['backward'],candidate)
    if info['failed'].any(): raise ValueError('Evaluation-grid inversion failed')
    clearance=np.column_stack([endpoint_clearance(np.isfinite(data['before_mm_h']),candidate),
                                endpoint_clearance(np.isfinite(data['after_mm_h']),candidate+displacement)])
    valid=info['converged'] & (clearance>=c['boundary_buffer_pixels']).all(axis=1)
    return candidate[valid],displacement[valid]/.3,clearance[valid]


def measure(data,prepared,points,origins,c,baseline=None):
    xy,uv,rejected=track(prepared,points,c['lk_parameters'])
    truth,clearance,valid=eligible_truth(data,xy,uv,c)
    use=~rejected & valid
    lookup={tuple(p):origin for p,origin in zip(points,origins)}
    origin=np.array([lookup[tuple(p)] for p in xy],dtype='U24')
    result=dict(detected_xy=points,detected_origin=origins,xy=xy,uv=uv,outlier=rejected,
        origin=origin,truth_pixels=truth,clearance_pixels=clearance,eligible=use,error_m_s=(uv-truth)/.3)
    if baseline is None: baseline=result
    ref=baseline['xy'][baseline['eligible']]
    baseuv=baseline['uv'][baseline['eligible']]/.3
    distance=nearest(ref,xy)
    gained=use & (distance>2.)
    distances=np.stack([at(perimeter_distance(data['before_mm_h'],t),xy) for t in [1.,2.,5.]])
    perimeter=distances.min(axis=0)<=2.
    result.update(gained=gained,perimeter=perimeter,distance_to_baseline_pixels=distance,
                  gained_baseline_prediction_error_m_s=idw(ref,baseuv,xy[gained])-truth[gained]/.3)
    query=data['evaluation_xy']; target=data['evaluation_truth_m_s']
    prediction=idw(xy[use],uv[use]/.3,query)
    oracle=idw(xy[use],truth[use]/.3,query)
    grid_error=prediction-target
    result.update(grid_prediction_m_s=prediction,grid_error_m_s=grid_error,
                  grid_oracle_error_m_s=oracle-target)
    # Fixed baseline gap subset, identical for every condition in this member.
    gap=nearest(ref,query)>10.
    lookup={tuple(p):i for i,p in enumerate(baseline['xy']) if baseline['eligible'][i]}
    pairs=[(i,lookup[tuple(p)]) for i,p in enumerate(xy) if use[i] and tuple(p) in lookup]
    a,b=np.array(pairs,int).reshape(-1,2).T
    shared_difference=np.linalg.norm((uv[a]-baseline['uv'][b])/.3,axis=1)
    row=dict(detected=len(points),tracked=len(xy),accepted=int((~rejected).sum()),eligible=int(use.sum()),
        sparse=metrics(result['error_m_s'][use]),gained=metrics(result['error_m_s'][gained]),
        gained_perimeter=int((gained & perimeter).sum()),
        gained_baseline_prediction=metrics(result['gained_baseline_prediction_error_m_s']),
        occupied_boxes=len(boxes(xy[use])),added_boxes=len(boxes(xy[use])-boxes(ref)),
        lost_boxes=len(boxes(ref)-boxes(xy[use])),baseline_tracks_lost=int((nearest(xy[use],ref)>2).sum()),
        grid=metrics(grid_error),grid_gaps=metrics(grid_error[gap]),grid_oracle=metrics(oracle-target),
        grid40=metrics(grid_error[(data['evaluation_clearance_pixels']>=40).all(axis=1)]),
        gained_per_origin={name:int((gained & (origin==name)).sum()) for name in np.unique(origins)},
        common_current=metrics(result['error_m_s'][a]),common_baseline=metrics(baseline['error_m_s'][b]),
        common_max_velocity_difference_m_s=float(shared_difference.max(initial=0.)))
    result['grid_gap']=gap
    return result,row


@contextmanager
def locked(output):
    with (output/'coordinator.lock').open('a') as handle:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield


def prepare(parent,output):
    if not json.loads((parent/'verification.json').read_text())['passed']:
        raise ValueError('Parent numerical verification is required')
    parent_config=json.loads((parent/'experiment.json').read_text())
    inventory=[]
    for member in range(parent_config['members']):
        path=parent/'members'/f'{member:03d}.npz'
        cp=json.loads(path.with_suffix('.json').read_text())
        if checksum(path)!=cp['sha256']: raise ValueError('Parent payload changed')
        inventory.append(dict(member=member,path=str(path.resolve()),sha256=cp['sha256']))
    output.mkdir(parents=True,exist_ok=False)
    c=dict(schema=1,created_utc=datetime.now(timezone.utc).isoformat(),parent=str(parent.resolve()),
        parent_config_sha256=checksum(parent/'experiment.json'),parent_acceptance_sha256=checksum(parent/'acceptance.json'),
        members=parent_config['members'],inputs=inventory,lk_parameters=parent_config['lk_parameters'],
        boundary_buffer_pixels=20.,tracking_threshold_mm_h=1.,tracking_contrast_dbr=.1,
        detector_specs=detector_specs(),conditions=conditions(),
        union_min_distance_pixels=5.,union_maximum=1000,novelty_distance_pixels=2.,gap_distance_pixels=10.,
        tracking='Original dBR pair, unchanged native preparation, per-image 0-255 scaling and uint8 conversion',
        detection='Native morphological opening and Shi-Tomasi on each detector image; binary images retain NaNs',
        union='Baseline first, then fixed detector order and native quality order; suppress distances strictly below 5 pixels; maximum 1000',
        fixed_grid='All initial >1 mm/h pixel centres with finite transport truth and source/true-destination clearance >=20 pixels; no detection-dependent selection',
        reconstruction='Unchanged sparse native outlier rejection, no declustering, fixed 8-neighbour IDW power=1.25; diagnostic, not fitted kriging',
        gap_grid='Fixed evaluation-grid points >10 km from eligible ORIGINAL baseline vectors, same subset for every condition',
        oracle='IDW using exact transport truth at eligible source coordinates; location-only diagnostic, not an achievable estimator',
        inference='Paired 16-member Monte Carlo comparisons, conditional on one observed parameter environment; exploratory detector matrix, no independent holdout')
    atomic_json(output/'experiment.json',serial(c))
    shutil.copyfile(parent/'experiment.json',output/'parent_experiment.json')
    for name in ['selected_field.bson','selected_characterisation.json','selection_candidates.json']:
        shutil.copyfile(parent/name,output/name)
    return c


def identity(output):
    from pysteps.feature.shitomasi import detection
    from pysteps.utils.images import morph_opening
    from . import perimeter_experiment,e2_numerics,e2_backward,cases_io,e2_sources
    functions=[detection,morph_opening,track_features,detect_outliers,prepare_lk_images,
               perimeter_experiment,e2_numerics,e2_backward,cases_io,e2_sources]
    paths=sorted({Path(inspect.getfile(f)).resolve() for f in functions}|{Path(__file__).resolve()})
    state=dict(config_sha256=checksum(output/'experiment.json'),sources={str(p):checksum(p) for p in paths},
               packages={p:version(p) for p in ['numpy','scipy','pysteps','pysteps-param','opencv-python']})
    path=output/'execution.json'
    if path.exists():
        if json.loads(path.read_text())!=state: raise ValueError('Changed execution identity: use a new archive')
    else:
        folder=output/'frozen_source';folder.mkdir()
        for i,p in enumerate(paths): shutil.copyfile(p,folder/f'{i:02d}_{p.name}')
        atomic_json(path,state)


def run(output):
    c=json.loads((output/'experiment.json').read_text());identity(output);cv2.setNumThreads(1)
    folder=output/'members';folder.mkdir(exist_ok=True)
    rows=[]
    with locked(output):
        for source in c['inputs']:
            member=source['member'];path=folder/f'{member:03d}.npz';cp=path.with_suffix('.json')
            if checksum(Path(source['path']))!=source['sha256']: raise ValueError('Frozen input changed')
            if cp.exists():
                record=json.loads(cp.read_text())
                if checksum(path)!=record['sha256']:raise ValueError('Output checkpoint changed')
                rows.extend(record['rows']);continue
            with np.load(source['path'],allow_pickle=False) as z:
                data={k:z[k] for k in ['before_mm_h','after_mm_h','backward']}
                parent_baseline={k:z['t1_d0.1__'+k] for k in ['detected_xy','xy','uv','outlier','eligible','truth_pixels']}
            images=np.stack([preprocess(data['before_mm_h'],1.,.1),preprocess(data['after_mm_h'],1.,.1)])
            prepared=prepare_lk_images(images,parameters=c['lk_parameters'])
            detections={s['name']:detect(data['before_mm_h'],s,c['lk_parameters']) for s in c['detector_specs']}
            query,target,clearance=evaluation_grid(data,c)
            data.update(evaluation_xy=query,evaluation_truth_m_s=target,evaluation_clearance_pixels=clearance)
            arrays={k:v for k,v in data.items() if k.startswith('evaluation_')}
            arrays.update({'detections__'+k:v for k,v in detections.items()})
            baseline=None;member_rows=[]
            for condition in c['conditions']:
                if len(condition['sources'])==1:
                    name=condition['sources'][0];points=detections[name]
                    origins=np.full(len(points),name,dtype='U24')
                else:
                    points,origins=combine(detections,condition['sources'],c['union_min_distance_pixels'],c['union_maximum'])
                result,row=measure(data,prepared,points,origins,c,baseline)
                if baseline is None:
                    baseline=result
                    for key,expected in parent_baseline.items():
                        np.testing.assert_allclose(result[key],expected,rtol=0,atol=0,equal_nan=True)
                row.update(member=member,condition=condition['name']);member_rows.append(row)
                arrays.update({condition['name']+'__'+k:v for k,v in result.items()})
            save_npz(path,arrays)
            atomic_json(cp,serial(dict(sha256=checksum(path),rows=member_rows)))
            rows.extend(member_rows)
            chosen={r['condition']:r for r in member_rows}
            print(f'Member {member+1}/{c["members"]}: baseline n={chosen["baseline"]["eligible"]} gridRMSE={chosen["baseline"]["grid"]["rmse_m_s"]:.3f}; union_all n={chosen["union_all"]["eligible"]} gridRMSE={chosen["union_all"]["grid"]["rmse_m_s"]:.3f}',flush=True)
        atomic_json(output/'per_member.json',rows)
        summarize(output,c,rows)


def summarize(output,c,rows):
    baseline={r['member']:r for r in rows if r['condition']=='baseline'}
    results=[]
    for condition in c['conditions']:
        group=[r for r in rows if r['condition']==condition['name']]
        mean={key:float(np.mean([r[key] for r in group])) for key in ['detected','tracked','accepted','eligible',
            'occupied_boxes','added_boxes','lost_boxes','baseline_tracks_lost','gained_perimeter']}
        for key in ['sparse','grid','grid_gaps','grid_oracle','grid40']:
            values=[r[key]['rmse_m_s'] for r in group if r[key]['n']]
            mean[key+'_rmse_m_s']=float(np.mean(values)) if values else None
        def pool(key):
            count=sum(r[key]['n'] for r in group)
            return dict(n=count,rmse_m_s=float(np.sqrt(sum(r[key]['n']*(r[key]['rmse_m_s'] or 0.)**2 for r in group)/count)) if count else None)
        def paired(key):
            diffs=np.array([r[key]['rmse_m_s']-baseline[r['member']][key]['rmse_m_s'] for r in group if r[key]['n'] and baseline[r['member']][key]['n']])
            if not len(diffs):return dict(n=0,mean_change_m_s=None,bootstrap95=None)
            boot=np.random.default_rng(2026120102).choice(diffs,(4000,len(diffs)),replace=True).mean(axis=1)
            return dict(n=len(diffs),mean_change_m_s=float(diffs.mean()),bootstrap95=np.quantile(boot,[.025,.975]).tolist(),members_improved=int((diffs<0).sum()))
        results.append(dict(condition=condition['name'],means=mean,gained=pool('gained'),
            gained_baseline_prediction=pool('gained_baseline_prediction'),common_current=pool('common_current'),common_baseline=pool('common_baseline'),
            max_common_velocity_difference_m_s=max(r['common_max_velocity_difference_m_s'] for r in group),
            paired_grid=paired('grid'),paired_grid_gaps=paired('grid_gaps'),paired_grid40=paired('grid40')))
    atomic_json(output/'summary.json',serial(dict(conditions=results,members=c['members'],
        weighting='Equal member means; gained/common subset RMSE pooled over vectors; paired bootstrap over 16 members',
        limitation='Exploratory, one parameter environment, same synthetic pairs as experiment 1, no evolution or independent holdout; fixed IDW reconstruction only')))
    atomic_json(output/'status.json',dict(complete=True,members=c['members'],conditions=len(c['conditions']),evaluations=len(rows)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--parent',type=Path)
    args=parser.parse_args()
    if args.action=='prepare': prepare(args.parent,args.output)
    else:run(args.output)


if __name__=='__main__': main()
