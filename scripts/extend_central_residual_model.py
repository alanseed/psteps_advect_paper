#!/usr/bin/env python
"""10-125 km practical ranges and 20-125 km fixed-cohort central structure."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import shutil
import warnings
from importlib.metadata import version

import numpy as np
from scipy.optimize import nnls
from psteps_advect import central_residual_model as model
from psteps_advect.corrected_pilots import write
from psteps_advect.e2_sources import checksum

ROOT=Path(__file__).resolve().parents[1]
BASE=Path('/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation')
PARENT=BASE/'robust_variograms_v1'
PREVIOUS=BASE/'central_residual_model_v1'
RANGES=np.arange(10.,125.0001,.5)
RATES=['slow','median','fast'];CONDITIONS=['transport','evolving']


def freeze(out):
    identity=dict(config_sha256=checksum(out/'experiment.json'),sources={str(p):checksum(p) for p in [Path(__file__).resolve(),Path(model.__file__).resolve()]},packages={n:version(n) for n in ['numpy','scipy']})
    path=out/'execution.json'
    if path.exists():assert json.loads(path.read_text())==identity
    else:
        write(path,identity);(out/'frozen_source').mkdir()
        for p in identity['sources']:shutil.copyfile(p,out/'frozen_source'/Path(p).name)


def prepare(out):
    out.mkdir(parents=True,exist_ok=False)
    accepted=json.loads((PARENT/'acceptance_manifest.json').read_text());old=json.loads((PREVIOUS/'acceptance_manifest.json').read_text());assert accepted['complete'] and old['complete']
    c=json.loads((PARENT/'experiment.json').read_text());inputs={name:accepted['files'][name] for name in ['summary.json','bootstrap_curves.npz','experiment.json']}
    for j in c['jobs']:
        name='blocks/'+j['block_id']+'.npz';inputs[name]=accepted['files'][name]
    write(out/'experiment.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),parent=str(PARENT),previous=str(PREVIOUS),
        parent_acceptance_sha256=checksum(PARENT/'acceptance_manifest.json'),previous_acceptance_sha256=checksum(PREVIOUS/'acceptance_manifest.json'),previous_fits_sha256=old['files']['fits.json'],inputs=inputs,
        clarification='10km means minimum allowed practical model range; maximum model range and maximum available fitted lag are125km. Minimum fitted lag remains20km. No250km bound is used.',
        range_grid_km=RANGES,range_definition='r95 is95% decorrelation distance; structured exponential exp(-log(20)*h/r95); scale=r95/log(20)',
        scenarios=['old_cohort_20_100','extended_cohort_20_100','extended_cohort_20_125'],primary='extended_cohort_20_125',
        cohorts='Rebuild fixed cohort from per-field bins: >=20 vectors and >=30 pairs in every20-125km bin. Retain all36 fixed environment/motion cells if supported.',
        uncertainty='Same1000 archived paired stratified block draws, recomputing cell-weighted extended-cohort curves. Median increments, U/V and component mean, all three rates and both conditions.',
        fit='Nonnegative intercept and partial sill; same bounded profile solver and linear benchmark as v1; midpoint/equal-bin fit. Do not interpret extrapolated intercept as identified physical nugget.',
        scope='Derived central-scale model only. No changes to any parent archives, rainfall, motion, LK extraction, detector, manuscript or remote.'))
    freeze(out)


def mean_cells(x):return np.nanmean(np.nanmean(x,axis=1),axis=(0,1))


def lag_cv(h,y):
    prediction={name:np.full(len(h),np.nan) for name in ['exponential','linear']}
    for lo,hi in [(20,40),(40,60),(60,80),(80,100),(100,126)]:
        held=(h>=lo)&(h<hi);train=~held
        if not held.any() or train.sum()<4:continue
        f=model.fit_curve(h[train],y[train],RANGES);r=f['range95']
        prediction['exponential'][held]=f['intercept'] if not np.isfinite(r) else model.exponential(h[held],f['intercept'],f['partial_sill'],r)
        prediction['linear'][held]=f['linear_intercept']+f['linear_slope']*h[held]
    return {name:float(np.nanmean((y-p)**2)) for name,p in prediction.items()}


def run(out):
    freeze(out);config=json.loads((out/'experiment.json').read_text())
    assert checksum(PARENT/'acceptance_manifest.json')==config['parent_acceptance_sha256']
    assert checksum(PREVIOUS/'acceptance_manifest.json')==config['previous_acceptance_sha256']
    for name,h in config['inputs'].items():assert checksum(PARENT/name)==h
    assert checksum(PREVIOUS/'fits.json')==config['previous_fits_sha256']
    parent_c=json.loads((PARENT/'experiment.json').read_text());s=json.loads((PARENT/'summary.json').read_text());edges=np.asarray(s['lag_edges_km']);mid=(edges[:-1]+edges[1:])/2
    field=np.full((6,32,6,3,2,2,len(mid)),np.nan)
    for job in parent_c['jobs']:
        with np.load(PARENT/'blocks'/(job['block_id']+'.npz')) as z:
            motions=sorted({(x['beta'],x['amplitude']) for x in job['inputs']})
            for index,source in enumerate(job['inputs']):
                loc=(job['environment'],job['block'],motions.index((source['beta'],source['amplitude'])),RATES.index(source['rate']),CONDITIONS.index(source['condition']))
                field[loc]=z['curves'][index,2]
    target=(edges[:-1]>=20)&(edges[1:]<=125)
    fixed=np.isfinite(field[...,target]).all(axis=(-1,-2));extended=np.where(fixed[...,None,None],field,np.nan)
    with np.load(PARENT/'bootstrap_curves.npz') as z:draws=z['draws'];old_boot=z['fixed_curves'][:,:,:,2].copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        mean=mean_cells(extended);boot=np.stack([mean_cells(extended[np.arange(6)[:,None],draw]) for draw in draws])
    old_mean=np.asarray(s['fixed_cohort_mean'],float)[:,:,2]
    old_reference={ (q['rate'],q['condition'],q['component']):q for q in json.loads((PREVIOUS/'fits.json').read_text())['rows']}
    rows=[];parameter_samples={};profile_checks=0;max_error=0.;legacy_checks=0
    for scenario,point,samples,max_lag in [('old_cohort_20_100',old_mean,old_boot,100),('extended_cohort_20_100',mean,boot,100),('extended_cohort_20_125',mean,boot,125)]:
        mask=(edges[:-1]>=20)&(edges[1:]<=max_lag);h=mid[mask]
        for ri,rate in enumerate(RATES):
            for ci,condition in enumerate(CONDITIONS):
                for component in ['U','V','mean']:
                    select=lambda x:x.mean(axis=-2) if component=='mean' else x[...,['U','V'].index(component),:]
                    y=select(point[ri,ci])[mask];ys=select(samples[:,ri,ci])[:,mask];assert np.isfinite(y).all() and np.isfinite(ys).all()
                    f=model.fit_curve(h,y,RANGES);b=model.fit_batch(h,ys,RANGES);key=f'{scenario}_{rate}_{condition}_{component}'
                    for name in ['range95','intercept','partial_sill','sill','scale_km','linear_intercept','linear_slope','at_upper_bound','at_lower_bound']:parameter_samples[key+'_'+name]=b[name]
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore',RuntimeWarning)
                        intervals={name:np.nanquantile(b[name],[.025,.5,.975]) for name in ['range95','intercept','partial_sill','sill','scale_km','linear_intercept','linear_slope']}
                    if scenario=='old_cohort_20_100':
                        legacy=model.fit_curve(h,y);old=old_reference[(rate,condition,component)]['fit']
                        for name in ['intercept','partial_sill','range95','sse']:np.testing.assert_allclose(legacy[name],old[name],rtol=1e-11,atol=1e-12)
                        legacy_checks+=1
                    for response in [y,ys[0],ys[-1]]:
                        direct=[]
                        for r in RANGES:
                            xx=np.column_stack([np.ones(len(h)),-np.expm1(-np.log(20)*h/r)])
                            coef,error=nnls(xx,response);direct.append(error**2)
                        ours=model.fit_batch(h,response,RANGES)['profile_sse'][0]
                        np.testing.assert_allclose(ours,direct,rtol=1e-8,atol=1e-10);max_error=max(max_error,float(np.max(abs(ours-direct))));profile_checks+=1
                    row=dict(scenario=scenario,rate=rate,condition=condition,component=component,fit=f,interval95=intervals,
                        bootstrap_at_upper_fraction=float(b['at_upper_bound'].mean()),bootstrap_at_lower_fraction=float(b['at_lower_bound'].mean()),defined_range_bootstraps=int(np.isfinite(b['range95']).sum()),
                        lag_band_prediction_mse=lag_cv(h,y),maximum_fitted_lag_km=max_lag)
                    rows.append(row)
                    if component=='mean' and condition=='evolving':print(scenario,rate,'r95',f['range95'],'cap%',100*row['bootstrap_at_upper_fraction'],flush=True)
    np.savez_compressed(out/'cohort_curves.npz',mean=mean,bootstrap=boot,field_mask=fixed,draws=draws)
    np.savez_compressed(out/'parameter_bootstrap.npz',**parameter_samples)
    write(out/'fits.json',dict(rows=rows,primary='extended_cohort_20_125',ranges=[10,125],fixed_cohort_fields=fixed.sum(axis=(0,1,2)),fixed_cohort_cells=(fixed.sum(axis=1)>0).sum(axis=(0,1)),range_definition=config['range_definition']))
    write(out/'verification.json',dict(passed=True,models=len(rows),bootstrap_fits=len(rows)*1000,range_minimum_km=10,range_maximum_km=125,maximum_fitted_lag_km=125,
        independent_nnls_profiles=profile_checks,independent_profile_grid_fits=profile_checks*len(RANGES),maximum_sse_difference=max_error,legacy_point_models_reproduced=legacy_checks,
        recomputed_extended_cohort_and_bootstrap=True,parent_identity_unchanged=True,source_sha256=checksum(__file__)))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    if args.action=='prepare':prepare(args.output)
    else:run(args.output)
