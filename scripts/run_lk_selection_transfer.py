"""Evaluate the frozen inclusion rule and the two LK baselines on Sydney transfer blocks."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import inspect
import json
from pathlib import Path

import cv2
import numpy as np

from check_lk_selection_stages import ARCHIVE, analyse, digest, read, replay, sample
from lk_selection_features import akl, case_name, predictors
from evaluate_lk_selection import evaluate_case, summarise

REPO = Path(__file__).resolve().parents[1]
RULE = REPO/'configs/experiments/lk_inclusion_sydney_v1.json'
BANK = ARCHIVE.parents[1]/'lk_selection_stage4_v1'
METHODS = ('accepted','ordinary','all_lk')
ENVIRONMENTS = (1,3,5)


def write(path, record):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')
    temp.replace(path)


def run_case(task):
    cv2.setNumThreads(1)
    env, block, identity = task
    case = case_name(env,block)
    checkpoint = BANK/(case+'.json')
    payload = BANK/(case+'.npz')
    if checkpoint.exists():
        record = read(checkpoint)
        if record['identity'] != identity or digest(payload) != record['payload_sha256']:
            raise ValueError(f'Stale checkpoint {case}')
        return record
    config = read(ARCHIVE/'experiment.json')
    frames, backward, source_hash = replay(ARCHIVE,config,case)
    rain = np.stack([frames[t]['rain_mm_h'] for t in (2,1)])
    settings = config['lk_parameters']
    prior, current = [akl.extract_sparse_vectors(np.stack([frames[t]['dbr'],frames[t-1]['dbr']]),
                      parameters=settings) for t in (1,2)]
    xy, uv = current.xy, current.uv
    truth = sample(backward,xy)
    valid_truth = sample(frames[2]['available'][None].astype(float),xy)[:,0] >= 1.-1e-10
    reasons = []
    if not len(xy): reasons.append('no_tracks')
    if not len(prior.xy): reasons.append('missing_previous_analysis')
    if not np.all(valid_truth) or not np.isfinite(truth).all(): reasons.append('incomplete_truth')
    if not (rain[0]>=1).any(): reasons.append('empty_wet_mask')
    if current.outlier_mask.all(): reasons.append('no_ordinary_survivors')
    x = np.full((len(xy),3),np.nan)
    if not reasons:
        features = predictors(rain,xy,uv,settings)
        previous = analyse(prior.xy,prior.uv,rain.shape[1:])
        x[:,:2] = features[:,[1,3]]
        x[:,2] = np.linalg.norm(uv-sample(previous,xy),axis=1)
    temp = payload.with_suffix('.tmp.npz')
    np.savez_compressed(temp,x=x, xy=xy,uv=uv,truth=truth,valid_truth=valid_truth,outlier=current.outlier_mask,
                        rain=rain[0],target=frames[3]['rain_mm_h'])
    temp.replace(payload)
    record = dict(case=case, environment=env, block=block, evolution=case.split('_')[-1], exclusions=reasons,
                  previous_vectors=len(prior.xy), vectors=len(xy), input_sha256=source_hash,
                  payload_sha256=digest(payload), identity=identity)
    if not reasons:
        fit = dict(read(RULE),columns=[0,1,2])
        row = dict(case=case, env=env, block=block,path=str(payload),error=np.linalg.norm(uv-truth,axis=1))
        record.update(evaluate_case((row,{'accepted':fit})))
    write(checkpoint,record)
    return record


def summary(rows):
    result = {name:summarise(rows,name) for name in METHODS}
    for name in ('reference','persistence'):
        result[name] = {}
        for q in ('1','5'):
            counts = [r['counts'][name][q] for r in rows]
            h,m,f = [sum(c[k] for c in counts) for k in ('hits','misses','false_alarms')]
            result[name]['csi_'+q] = h/(h+m+f) if h+m+f else None
    return result


def summarise_run(rows):
    scored = [r for r in rows if not r['exclusions']]
    groups = {e:[r for r in scored if r['environment']==e] for e in ENVIRONMENTS}
    storms = {e:summary(group) for e,group in groups.items()}
    equal = {m:{k:float(np.mean([storms[e][m][k] for e in ENVIRONMENTS])) for k in storms[1][m]} for m in storms[1]}
    rates = {}
    for rate in ('slow','median','fast'):
        by_env = [summary([r for r in group if r['evolution']==rate]) for group in groups.values()]
        rates[rate] = {m:float(np.mean([s[m]['rmse'] for s in by_env])) for m in METHODS}
    rng = np.random.default_rng(20261209)
    paired = []
    for group in groups.values():
        index = rng.integers(len(group),size=(10000,len(group)))
        delta = np.array([r['scores']['ordinary']['rmse']-r['scores']['accepted']['rmse'] for r in group])
        draws = [delta[index].mean(axis=1)]
        for q in ('1','5'):
            csi = {}
            for name in ('ordinary','accepted'):
                counts = np.array([[r['counts'][name][q][k] for k in ('hits','misses','false_alarms')] for r in group])
                totals = counts[index].sum(axis=1)
                csi[name] = totals[:,0]/totals.sum(axis=1)
            draws.append(csi['accepted']-csi['ordinary'])
        paired.append(draws)
    ci = np.quantile(np.mean(paired,axis=0),[.025,.975],axis=1).T
    return dict(scored=len(scored),by_environment=storms,equal_environment=equal,evolution_rmse=rates,
                paired_intervals=dict(zip(('rmse_gain_km','csi_gain_1','csi_gain_5'),ci.tolist())))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=8)
    args = p.parse_args()
    rule = read(RULE)
    assert digest(RULE)=='81ec5b24d3303960e78e9611d6ab420f8e1831f9c62c1ae3d969a64f407e518b'
    stage3 = REPO/rule['stage3_report']
    assert digest(stage3)==rule['stage3_report_sha256']
    assert rule['features']==['lk_patch_quality','closure_km','temporal_departure_km']
    assert digest(ARCHIVE/'experiment.json')==read(stage3)['archive_manifest_sha256']
    transfer = [e for e in read(ARCHIVE/'experiment.json')['environments'] if e['split']=='transfer']
    assert {e['environment'] for e in transfer}==set(ENVIRONMENTS)
    BANK.mkdir(exist_ok=True)
    files = [Path(__file__),RULE,ARCHIVE/'experiment.json',*[Path(inspect.getfile(f)) for f in
             (evaluate_case,replay,predictors,akl.extract_sparse_vectors,akl.advected_patch_quality,akl.ClassifiedAdvection)]]
    identity = {str(f):digest(f) for f in files}
    tasks = [(env,block,identity) for block in range(32) for env in ENVIRONMENTS]
    with ProcessPoolExecutor(args.workers) as pool:
        rows = []
        for r in pool.map(run_case,tasks):
            rows.append(r)
            print(len(rows),r['case'],r['exclusions'],flush=True)
    report = dict(identity=identity, environments=[{k:e[k] for k in ('storm_id','environment','source_time_utc')} for e in transfer],
                  **summarise_run(rows),cases=[{k:v for k,v in r.items() if k!='identity'} for r in rows])
    write(BANK/'evaluation.json', report)


if __name__=='__main__':
    main()
