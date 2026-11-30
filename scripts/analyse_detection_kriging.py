#!/usr/bin/env python
"""Frozen Matérn/OK reanalysis of experiment-2 sparse observations.

No detector, tracker, source images or observation eligibility is changed.
"""
import argparse
import csv
from datetime import datetime, timezone
import inspect
from importlib.metadata import version
import json
from pathlib import Path
import shutil

import numpy as np
from scipy.linalg import solve
from scipy.spatial.distance import cdist
from scipy.special import gamma,kv
from pysteps_param.advection._kriging import OrdinaryKriging

from psteps_advect.e2_sources import checksum
from psteps_advect.perimeter_experiment import metrics,save_npz


def write(path,value):path.write_text(json.dumps(value,indent=2)+'\n')


def independent_correlation(distance,settings):
    z=np.sqrt(2*settings['smoothness'])*distance/settings['scale_km']
    result=np.ones_like(z);positive=z>0
    result[positive]=2**(1-settings['smoothness'])/gamma(settings['smoothness'])*z[positive]**settings['smoothness']*kv(settings['smoothness'],z[positive])
    return result


def independent_ok(xy,values,query,s):
    # Independent augmented system with exact Bessel evaluation, no lookup.
    covariance=independent_correlation(cdist(xy,xy),s)
    covariance+=np.eye(len(xy))*(s['nugget_to_sill_ratio']+s['diagonal_jitter'])
    system=np.block([[covariance,np.ones((len(xy),1))],[np.ones((1,len(xy))),np.zeros((1,1))]])
    coefficients=solve(system,np.r_[values,np.zeros((1,values.shape[1]))],assume_a='sym')
    prediction=independent_correlation(cdist(query,xy),s)@coefficients[:-1]+coefficients[-1]
    return prediction


def model_predictions(xy,values,query,settings):
    model=OrdinaryKriging.fit(xy,values,**settings)
    return model.predict(query)[0]


def prepare(parent,output):
    if not json.loads((parent/'verification.json').read_text())['passed']:raise ValueError('Unverified parent')
    source=Path.home()/'data/alan/psteps_advect_data/runs'
    manifest=source/'motion_reconstruction/syd_2025_matern_ok_motion_v1/manifest.json'
    observed=source/'lk_variograms/spatial_structure_v1/summary.json'
    operational=json.loads(manifest.read_text())['interpolation']
    operational={k:v for k,v in operational.items() if k!='chunk_size'}
    fits=json.loads(observed.read_text())['fits']
    empirical=[]
    for component in ['U','V']:
        nugget,sill,scale,nu=fits[component]['matern']['parameters']
        empirical.append(dict(smoothness=nu,scale_km=scale,nugget_to_sill_ratio=nugget/sill,
            diagonal_jitter=1e-8,lookup_step_km=.02,lookup_max_distance_km=600.))
    inputs=[]
    for path in sorted((parent/'members').glob('*.npz')):
        expected=json.loads(path.with_suffix('.json').read_text())['sha256']
        if checksum(path)!=expected:raise ValueError('Parent checksum failure')
        inputs.append(dict(member=int(path.stem),path=str(path.resolve()),sha256=expected))
    output.mkdir(parents=True,exist_ok=False)
    parent_config=json.loads((parent/'experiment.json').read_text())
    settings=dict(created_utc=datetime.now(timezone.utc).isoformat(),parent=str(parent.resolve()),
        parent_config_sha256=checksum(parent/'experiment.json'),parent_acceptance_sha256=checksum(parent/'acceptance.json'),
        inputs=inputs,conditions=[r['name'] for r in parent_config['conditions']],
        models=dict(archived_reconstruction=[operational,operational],observed_component_fits=empirical),
        model_sources={str(manifest):checksum(manifest),str(observed):checksum(observed)},
        notes='Two fixed specifications, no fitting on test truth. Observed component fits describe sparse apparent motion, not identified latent transport covariance; their near-zero nugget is not evidence of negligible LK error. Nugget is divided by structured sill, not total sill.',
        evaluation='Identical original-rain grid and fixed baseline >10km gap subset as experiment 2. All 22 unchanged accepted eligible vector sets. Velocity and errors m/s; x,y km at 1km spacing.',
        oracle='Same kriging specification applied to exact transport displacements at observation locations; not independently optimised, not a pure geometry optimum.')
    write(output/'experiment.json',settings)
    for source_path in [manifest,observed]:shutil.copyfile(source_path,output/('source_'+source_path.name))
    return settings


def run(output):
    c=json.loads((output/'experiment.json').read_text())
    paths=sorted({Path(__file__).resolve(),Path(inspect.getfile(OrdinaryKriging)).resolve(),
                  Path(inspect.getfile(metrics)).resolve(),Path(inspect.getfile(checksum)).resolve()})
    sources={str(p):checksum(p) for p in paths}
    identity=dict(config_sha256=checksum(output/'experiment.json'),sources=sources,
                  packages={p:version(p) for p in ['numpy','scipy','pysteps-param']})
    if (output/'execution.json').exists():
        if json.loads((output/'execution.json').read_text())!=identity:raise ValueError('Changed source/config identity')
    else:
        write(output/'execution.json',identity)
        folder=output/'frozen_source';folder.mkdir()
        for i,name in enumerate(sources):shutil.copyfile(name,folder/f'{i:02d}_{Path(name).name}')
    folder=output/'members';folder.mkdir(exist_ok=True)
    rows=[];maximum_direct_difference=0.
    for source in c['inputs']:
        member=source['member'];path=folder/f'{member:03d}.npz';checkpoint=path.with_suffix('.json')
        if checksum(Path(source['path']))!=source['sha256']:raise ValueError('Changed parent payload')
        if checkpoint.exists():
            r=json.loads(checkpoint.read_text());assert checksum(path)==r['sha256']
            rows.extend(r['rows']);maximum_direct_difference=max(maximum_direct_difference,r['max_direct_difference_m_s']);continue
        with np.load(source['path'],allow_pickle=False) as z:data={k:z[k] for k in z.files}
        query=data['evaluation_xy'];target=data['evaluation_truth_m_s'];clear=data['evaluation_clearance_pixels']
        arrays={k:data[k] for k in ['evaluation_xy','evaluation_truth_m_s','evaluation_clearance_pixels']}
        member_rows=[];member_direct_difference=0.;predictions={}
        for name in c['conditions']:
            use=data[name+'__eligible'];xy=data[name+'__xy'][use]
            values=data[name+'__uv'][use]/.3;truth=data[name+'__truth_pixels'][use]/.3
            gaps=data[name+'__grid_gap']
            for model,settings in c['models'].items():
                columns=[]
                for component in range(2):
                    paired=np.column_stack([values[:,component],truth[:,component]])
                    result=model_predictions(xy,paired,query,settings[component]);columns.append(result)
                    if member==0 and name in ['baseline','union_all']:
                        independent=independent_ok(xy,paired,query,settings[component])
                        difference=float(abs(result-independent).max())
                        member_direct_difference=max(member_direct_difference,difference)
                        if difference>1e-4:raise ValueError('Lookup/production differs materially from independent direct OK')
                predicted=np.column_stack([column[:,0] for column in columns])
                oracle=np.column_stack([column[:,1] for column in columns])
                error=predicted-target;oracle_error=oracle-target
                tag=model+'__'+name+'__'
                arrays.update({tag+'prediction_m_s':predicted,tag+'oracle_prediction_m_s':oracle})
                predictions[model,name]=predicted
                member_rows.append(dict(member=member,model=model,condition=name,eligible=int(use.sum()),
                    grid=metrics(error),gaps=metrics(error[gaps]),grid40=metrics(error[(clear>=40).all(axis=1)]),
                    oracle=metrics(oracle_error),idw=metrics(data[name+'__grid_error_m_s'])))
        save_npz(path,arrays)
        write(checkpoint,dict(sha256=checksum(path),rows=member_rows,max_direct_difference_m_s=member_direct_difference))
        rows.extend(member_rows);maximum_direct_difference=max(maximum_direct_difference,member_direct_difference)
        print(f'Member {member+1}/{len(c["inputs"])} complete',flush=True)
    write(output/'per_member.json',rows)
    summary=[]
    for model in c['models']:
        base={r['member']:r for r in rows if r['model']==model and r['condition']=='baseline'}
        for name in c['conditions']:
            group=[r for r in rows if r['model']==model and r['condition']==name]
            result=dict(model=model,condition=name,eligible=float(np.mean([r['eligible'] for r in group])))
            for key in ['grid','gaps','grid40','oracle','idw']:
                result[key+'_rmse_m_s']=float(np.mean([r[key]['rmse_m_s'] for r in group]))
            for key in ['grid','gaps','grid40']:
                delta=np.array([r[key]['rmse_m_s']-base[r['member']][key]['rmse_m_s'] for r in group])
                draws=np.random.default_rng(2026120103).choice(delta,(4000,len(delta)),replace=True).mean(axis=1)
                result[key+'_change_m_s']=float(delta.mean());result[key+'_change_ci95']=np.quantile(draws,[.025,.975]).tolist()
            summary.append(result)
    write(output/'summary.json',dict(conditions=summary,weighting='Equal member means; paired bootstrap across 16 members. Exploratory intervals, no multiple-comparison correction.'))
    with (output/'summary.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(summary[0]));writer.writeheader();writer.writerows(summary)
    # Independent readback of EVERY prediction and aggregate mean.
    for source in c['inputs']:
        path=folder/f'{source["member"]:03d}.npz';cp=json.loads(path.with_suffix('.json').read_text())
        assert checksum(path)==cp['sha256']
        with np.load(path,allow_pickle=False) as z:
            target=z['evaluation_truth_m_s']
            for r in cp['rows']:
                values=z[r['model']+'__'+r['condition']+'__prediction_m_s']
                independent_rmse=float(np.sqrt(np.mean(np.sum((values-target)**2,axis=1))))
                assert abs(independent_rmse-r['grid']['rmse_m_s'])<1e-12
    write(output/'verification.json',dict(passed=True,members=len(c['inputs']),conditions=len(c['conditions']),models=len(c['models']),
        evaluations=len(rows),independent_direct_augmented_checks=8,max_direct_vs_lookup_difference_m_s=maximum_direct_difference,
        all_payload_hashes_and_prediction_rmse_verified=True))
    write(output/'status.json',dict(complete=True,evaluations=len(rows)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--parent',type=Path);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.parent,args.output)
    else:run(args.output)


if __name__=='__main__':main()
