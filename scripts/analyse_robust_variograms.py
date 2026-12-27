#!/usr/bin/env python
"""Frozen, restartable robust variogram diagnostics on corrected E5 residuals."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.special import ndtri
from psteps_advect import robust_variograms as rv
from psteps_advect.response_filters import pair_indices
from psteps_advect.spatial_structure import EDGES
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write
from psteps_advect.perimeter_experiment import save_npz
from psteps_advect.e2_experiment import exclusive

PARENT=Path('/home/alanseed/data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_main_v1')
ROOT=Path(__file__).resolve().parents[1]


def prepare(out):
    accepted=json.loads((PARENT/'acceptance_manifest.json').read_text());assert accepted['complete'] and accepted['numerical_audit_passed']
    c=json.loads((PARENT/'experiment.json').read_text());out.mkdir(parents=True,exist_ok=False)
    jobs=[]
    for job in c['jobs']:
        inputs=[]
        for source in job['e5_inputs']:
            for rate in c['rates']:
                for condition in ['transport','evolving']:
                    key=f'{source["key"]}_{rate}_{condition}';relative='pairs/e5/'+key+'.npz'
                    inputs.append(dict(key=key,path=str(PARENT/relative),sha256=accepted['files'][relative],
                        beta=source['beta'],amplitude=source['amplitude'],rate=rate,condition=condition))
        jobs.append(dict(environment=job['environment'],block=job['block'],block_id=job['block_id'],split=job['split'],inputs=inputs))
    config=dict(created_utc=datetime.now(timezone.utc).isoformat(),parent=str(PARENT),parent_acceptance_sha256=checksum(PARENT/'acceptance_manifest.json'),
        parent_verification_sha256=checksum(PARENT/'verification.json'),jobs=jobs,expected_pairs=6912,independent_blocks=192,
        methods=list(rv.METHODS),minimum_vectors=20,minimum_pairs=30,lag_edges_km=EDGES,
        residual='LK velocity minus Gaussian8-filtered saved backward truth, physical m/s; same t0 -> t-5 tracks and eligibility as parent.',
        main_comparison='Ordinary, Cressie-Hawkins and Gaussian-calibrated median absolute increments on identical full eligible locations and lag pairs.',
        estimator_constants=dict(cressie_hawkins=[.457,.494,.045],median_factor=rv.MEDIAN_FACTOR),
        secondary='Retained95 ordinary semivariogram drops ceil(n/20) largest residual norms; different support, never used as an outlier detector.',
        tail_influence='Fraction of ordinary squared-increment energy, and fraction of pairs, incident to ceil(n*f) largest residual-norm vectors, f=0.01/0.05. Average component energy fractions equally; no independent outlier variance inferred.',
        inference='Equal fields per fixed environment/beta/amplitude cell and supported cells equally for each lag; 1000 stratified paired block resamples. Pairs sharing vectors are not independent replicates.',
        shape='Descriptive equal-bin straight-line fits on 20-100 km; intercept extrapolated, not identified nugget. Robust central scale differs from unconditional second moment under non-Gaussian increments.',
        controls='Gaussian exponential covariance, variance1 range10/40km, 128 draws x six actual sparse supports, paired 20/-15 m/s isolated spike. Fixed seed; no rejected fields.',
        references=['https://doi.org/10.1007/BF01035243','https://r-spatial.github.io/gstat/reference/variogram.html'],
        bounds='No rainfall regeneration, tracking changes, covariance-family selection, kriging detector, manuscript edits or remote publication.')
    write(out/'experiment.json',config)
    freeze(out)
    print('Prepared 192 blocks / 6912 frozen E5 pairs',flush=True)


def freeze(out):
    import psteps_advect.response_filters as rf
    import psteps_advect.spatial_structure as ss
    paths=[Path(__file__).resolve(),Path(rv.__file__).resolve(),Path(rf.__file__).resolve(),Path(ss.__file__).resolve()]
    identity=dict(config_sha256=checksum(out/'experiment.json'),sources={str(p):checksum(p) for p in paths},packages={n:version(n) for n in ['numpy','scipy']})
    path=out/'execution.json'
    if path.exists():assert json.loads(path.read_text())==identity,'Analysis execution identity changed'
    else:
        write(path,identity);folder=out/'frozen_source';folder.mkdir()
        for p in paths:shutil.copyfile(p,folder/p.name)


def block(arguments):
    out,job=arguments;out=Path(out);cp=out/'blocks'/(job['block_id']+'.json')
    if cp.exists():
        old=json.loads(cp.read_text())
        for name,h in old['files'].items():assert checksum(out/name)==h
        return job['block_id'],True
    rows=[];keys=[];parents={}
    for source in job['inputs']:
        path=Path(source['path']);assert checksum(path)==source['sha256'],path
        with np.load(path,allow_pickle=False) as z:
            use=z['gaussian8_eligible'];xy=z['xy'][use];residual=z['velocity_m_s'][use]-z['predictions'][3,use]
        rows.append(rv.field_variograms(xy,residual));keys.append(source['key']);parents[source['key']]=source['sha256']
    names=['curves','pair_counts','retained_pair_counts','tail_energy_fraction','tail_pair_fraction','n','removed_counts']
    arrays={name:np.stack([r[name] for r in rows]) for name in names};arrays['keys']=np.asarray(keys)
    payload=out/'blocks'/(job['block_id']+'.npz');payload.parent.mkdir(exist_ok=True)
    save_npz(payload,arrays)
    write(cp,dict(block_id=job['block_id'],fields=len(rows),parent_payloads=parents,files={str(payload.relative_to(out)):checksum(payload)}))
    return job['block_id'],False


def run(out,workers):
    freeze(out);c=json.loads((out/'experiment.json').read_text())
    assert checksum(PARENT/'acceptance_manifest.json')==c['parent_acceptance_sha256']
    with exclusive(out/'coordinator.lock'):
        with ProcessPoolExecutor(max_workers=workers) as pool:
            tasks=[pool.submit(block,(str(out),job)) for job in c['jobs']]
            for n,future in enumerate(as_completed(tasks),1):
                key,resumed=future.result()
                if n%16==0:print(f'{n}/192 blocks: {key} {"verified" if resumed else "computed"}',flush=True)
    write(out/'status.json',dict(complete=True,blocks=192,pairs=6912))


def gaussian_controls(out):
    freeze(out)
    c=json.loads((out/'experiment.json').read_text());rng=np.random.default_rng(2026120107);controls=[]
    for environment in range(6):
        job=next(j for j in c['jobs'] if j['environment']==environment and j['block']==0)
        source=next(s for s in job['inputs'] if s['beta']==2.7 and s['amplitude']==.75 and s['rate']=='median' and s['condition']=='transport')
        assert checksum(Path(source['path']))==source['sha256']
        with np.load(source['path']) as z:xy=z['xy'][z['gaussian8_eligible']]
        i,j,b=pair_indices(xy);distance=np.linalg.norm(xy[:,None]-xy[None,:],axis=2)
        for correlation_range in [10.,40.]:
            covariance=np.exp(-distance/correlation_range);cholesky=np.linalg.cholesky(covariance+np.eye(len(xy))*1e-12)
            count=np.bincount(b,minlength=len(EDGES)-1);target=np.full(len(count),np.nan)
            np.divide(np.bincount(b,weights=1-np.exp(-distance[i,j]/correlation_range),minlength=len(count)),count,out=target,where=count>=30)
            clean=[];contaminated=[]
            for draw in range(128):
                r=cholesky@rng.standard_normal((len(xy),2));q=rv.field_variograms(xy,r);clean.append(q['curves'][:3])
                r=r.copy();r[rng.integers(len(xy))]+=[20.,-15.];q=rv.field_variograms(xy,r);contaminated.append(q['curves'][:3])
            clean=np.array(clean);contaminated=np.array(contaminated)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                controls.append(dict(environment=environment,range_km=correlation_range,n=len(xy),target=target,pair_counts=count,
                    clean_mean=np.nanmean(clean,axis=(0,2)),clean_se=np.nanstd(clean.mean(axis=2),axis=0,ddof=1)/np.sqrt(128),
                    spike_mean=np.nanmean(contaminated,axis=(0,2)),paired_spike_change=np.nanmean(contaminated-clean,axis=(0,2))))
    write(out/'gaussian_controls.json',dict(draws_per_support=128,supports=6,ranges_km=[10,40],seed=2026120107,rows=controls,
        note='Known Gaussian covariance at actual eligible locations; broad-bin scale mixtures and dependent increments can bias robust estimators. Spike comparisons use the same latent Gaussian draws.'))
    print('Gaussian spatial controls complete',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run','controls']);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.output)
    elif args.action=='run':run(args.output,args.workers)
    else:gaussian_controls(args.output)


if __name__=='__main__':main()
