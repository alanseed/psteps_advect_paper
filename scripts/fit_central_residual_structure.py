#!/usr/bin/env python
"""Bounded fits to archived median-increment residual semivariograms."""
import argparse
from datetime import datetime,timezone
from pathlib import Path
import shutil
import json
import warnings
from importlib.metadata import version

import numpy as np
from scipy.optimize import nnls
from psteps_advect import central_residual_model as model
from psteps_advect.corrected_pilots import write
from psteps_advect.e2_sources import checksum

ROOT=Path(__file__).resolve().parents[1]
PARENT=Path('/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/robust_variograms_v1')


def freeze(out):
    paths=[Path(__file__).resolve(),Path(model.__file__).resolve()]
    identity=dict(config_sha256=checksum(out/'experiment.json'),sources={str(p):checksum(p) for p in paths},packages={n:version(n) for n in ['numpy','scipy']})
    path=out/'execution.json'
    if path.exists():assert json.loads(path.read_text())==identity,'Fit implementation changed'
    else:
        write(path,identity);(out/'frozen_source').mkdir()
        for p in paths:shutil.copyfile(p,out/'frozen_source'/p.name)


def prepare(out):
    out.mkdir(parents=True,exist_ok=False)
    parent=json.loads((PARENT/'acceptance_manifest.json').read_text());assert parent['complete'] and parent['numerical_checks_passed']
    names=['summary.json','bootstrap_curves.npz','diagnostics.json','gaussian_controls.json']
    sources={name:checksum(PARENT/name) for name in names}
    for name,h in sources.items():assert h==parent['files'][name]
    config=dict(created_utc=datetime.now(timezone.utc).isoformat(),parent=str(PARENT),parent_acceptance_sha256=checksum(PARENT/'acceptance_manifest.json'),inputs=sources,
        primary='Median-increment semivariogram on fields with support in every 20-100km bin; U/V separately and component mean; three rates and transport/evolving controls.',
        range_definition='Structured exponential correlation exp(-log(20)*h/r95); r95 is 95% decorrelation distance, constrained 5-100km. Conventional exponential scale =r95/log(20).',
        range_grid_km=model.RANGES,intercept_sill_bounds='Nonnegative positive-lag intercept and partial sill. Intercept not identified physical nugget because no short-lag observations are fitted.',
        lags='Primary 20-100km bin midpoints, equal bin weights. Sensitivities 20-60/80km on the same fixed field cohort; maximum r95 remains100km in all windows.',
        benchmark='Nonnegative intercept plus nonnegative linear slope, finite-lag descriptive benchmark, not stationary covariance.',
        uncertainty='Reuse all 1000 paired six-environment block resamples, fixed fields and support exactly as parent. Boundary frequency and parameter percentiles reported; no independent-pair assumption.',
        comparison='Cressie-Hawkins and ordinary curves: point fits on same fixed cohort. Median available-field curves: point fits only, changed lag support.',
        diagnostic_prediction='Leave contiguous lag bands20-40/40-60/60-80/80-100km out; equal-bin prediction MSE, descriptive because bins are correlated.',
        meaning='Candidate model of Gaussian-calibrated central increment structure; not unconditional covariance, a validated post-QC error model, or an outlier detector.',
        constraint_warning='A fit or bootstrap mass at100km is a boundary-constrained result, not evidence that the physical range equals100km.',
        scope='Existing sealed observations/tracks and robust parents unchanged. No new fields, detector, manuscript edits or publication.')
    write(out/'experiment.json',config);freeze(out)
    print('Prepared bounded central-residual model analysis',flush=True)


def bin_cv(h,y):
    prediction={name:np.full(len(h),np.nan) for name in ['exponential','linear']}
    for lo,hi in [(20,40),(40,60),(60,80),(80,100)]:
        held=(h>=lo)&(h<hi);train=~held
        if not held.any() or train.sum()<4:continue
        fit=model.fit_curve(h[train],y[train]);r=fit['range95']
        prediction['exponential'][held]=fit['intercept'] if not np.isfinite(r) else model.exponential(h[held],fit['intercept'],fit['partial_sill'],r)
        prediction['linear'][held]=fit['linear_intercept']+fit['linear_slope']*h[held]
    return {name:float(np.nanmean((y-p)**2)) for name,p in prediction.items()}


def process(out):
    freeze(out);c=json.loads((out/'experiment.json').read_text());parent=Path(c['parent'])
    assert checksum(parent/'acceptance_manifest.json')==c['parent_acceptance_sha256']
    for name,h in c['inputs'].items():assert checksum(parent/name)==h
    summary=json.loads((parent/'summary.json').read_text());edges=np.asarray(summary['lag_edges_km']);mid=(edges[:-1]+edges[1:])/2
    fixed=np.asarray(summary['fixed_cohort_mean'],float);available=np.asarray(summary['mean'],float)
    with np.load(parent/'bootstrap_curves.npz') as z:draws=z['fixed_curves'].copy()
    rows=[];bootstrap_payload={};independent_checks=0;max_difference=0.
    for ri,rate in enumerate(summary['rates']):
        for ci,condition in enumerate(summary['conditions']):
            for component in ['U','V','mean']:
                def select(a):return a.mean(axis=-2) if component=='mean' else a[...,['U','V'].index(component),:]
                y=select(fixed[ri,ci,2]);ys=select(draws[:,ri,ci,2]);mask=(edges[:-1]>=20)&(edges[1:]<=100)&np.isfinite(y)&np.isfinite(ys).all(axis=0)
                assert mask.sum()>=6
                h=mid[mask];response=y[mask];fit=model.fit_curve(h,response);boots=model.fit_batch(h,ys[:,mask])
                key=f'{rate}_{condition}_{component}'
                for name in ['intercept','partial_sill','sill','range95','scale_km','sse','at_upper_bound','at_lower_bound','linear_intercept','linear_slope','linear_sse']:bootstrap_payload[key+'_'+name]=boots[name]
                interval={}
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore',RuntimeWarning)
                    for name in ['intercept','partial_sill','sill','range95','scale_km','linear_intercept','linear_slope']:
                        interval[name]=np.nanquantile(boots[name],[.025,.5,.975])
                sensitivities={}
                for maximum in [60,80,100]:
                    use=(edges[:-1]>=20)&(edges[1:]<=maximum)&np.isfinite(y)
                    sensitivities[str(maximum)]=model.fit_curve(mid[use],y[use])
                comparators={}
                for mi,name in [(0,'ordinary'),(1,'cressie_hawkins')]:comparators[name]=model.fit_curve(h,select(fixed[ri,ci,mi])[mask])
                other=select(available[ri,ci,2]);comparators['median_available_fields']=model.fit_curve(mid[mask],other[mask])
                fraction_upper=float(np.mean(boots['at_upper_bound']));fraction_lower=float(np.mean(boots['at_lower_bound']))
                rng_defined=int(np.isfinite(boots['range95']).sum())
                rinterval=np.asarray(interval['range95'])
                interior=(not fit['at_upper_bound'] and not fit['at_lower_bound'] and np.isfinite(fit['range95']) and rinterval[0]>5 and rinterval[2]<100)
                # Independent NNLS profiles for point estimate and first/last block resamples.
                for target in [response,ys[0,mask],ys[-1,mask]]:
                    direct=[]
                    for r95 in model.RANGES:
                        xx=np.column_stack([np.ones(len(h)),-np.expm1(-np.log(20)*h/r95)])
                        coef,error=nnls(xx,target);direct.append(error**2)
                    ours=model.fit_batch(h,target)['profile_sse'][0]
                    np.testing.assert_allclose(ours,direct,rtol=1e-8,atol=1e-10)
                    max_difference=max(max_difference,float(np.max(abs(ours-direct))));independent_checks+=1
                cv=bin_cv(h,response)
                row=dict(rate=rate,condition=condition,component=component,fit=fit,interval95=interval,bootstrap_at_upper_fraction=fraction_upper,
                    bootstrap_at_lower_fraction=fraction_lower,defined_range_bootstraps=rng_defined,range_interval_interior=bool(interior),
                    fixed_cohort_fields=np.asarray(summary['fixed_cohort_fields'])[ri,ci],fixed_cohort_cells=np.asarray(summary['fixed_cohort_cells'])[ri,ci],
                    lag_window_sensitivities=sensitivities,estimator_support_sensitivities=comparators,lag_band_prediction_mse=cv,
                    note='Capped estimates and intervals are conditional on r95<=100km. An interior interval is a descriptive resolution diagnostic, not covariance validation.')
                rows.append(row);print(key,'r95',fit['range95'],'cap%',100*fraction_upper,flush=True)
    write(out/'fits.json',dict(rows=rows,range_definition=c['range_definition'],parent_acceptance_sha256=c['parent_acceptance_sha256']))
    np.savez_compressed(out/'parameter_bootstrap.npz',**bootstrap_payload)
    write(out/'verification.json',dict(passed=True,models=len(rows),bootstrap_fits=len(rows)*1000,independent_nnls_profiles=independent_checks,
        independent_profile_grid_fits=independent_checks*len(model.RANGES),maximum_profile_sse_difference=max_difference,
        parent_inputs_and_identity_verified=True,range_bound_km=100,source_sha256=checksum(__file__)))
    print('Full fitting and independent profile verification complete',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    if args.action=='prepare':prepare(args.output)
    else:process(args.output)
