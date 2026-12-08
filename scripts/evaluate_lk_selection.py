"""Tune and compare the four LK inclusion rules on development storms only."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from pysteps_param.advection._kriging import OrdinaryKriging

from check_lk_selection_stages import analyse, contingency, digest, forecast, matern_ok_parameters
from lk_selection_features import ARCHIVE, NAMES, ROOT, case_name

STORMS = (0, 2, 4)
FRACTIONS = (0., .05, .1, .2, .35, .5)
SETS = dict(compact=[1,3], compact_time=[1,3,8], full=list(range(8)), full_time=list(range(9)))
SETTINGS = matern_ok_parameters()
FIT_SETTINGS = {k:v for k,v in SETTINGS.items() if k != 'chunk_size'}


def fit_models(rows):
    matrix = np.concatenate([r['x'] for r in rows])
    y = np.concatenate([r['error'] > 1.5 for r in rows])
    fitted = {}
    for name, columns in SETS.items():
        x = matrix[:,columns]
        median = np.nanmedian(x, axis=0)
        filled = np.where(np.isfinite(x), x, median)
        scaler = StandardScaler().fit(filled)
        model = LogisticRegression(C=1., max_iter=1000).fit(scaler.transform(filled), y)
        assert model.n_iter_[0] < 1000
        fitted[name] = dict(columns=columns, features=[NAMES[i] for i in columns], median=median.tolist(),
                mean=scaler.mean_.tolist(), scale=scaler.scale_.tolist(),
                coef=model.coef_[0].tolist(), intercept=float(model.intercept_[0]))
    return fitted


def retain(x, fit, fraction):
    values = x[:,fit['columns']]
    values = np.where(np.isfinite(values), values, fit['median'])
    z = (values-fit['mean'])/fit['scale']
    risk = expit(z @ fit['coef'] + fit['intercept'])
    keep = np.ones(len(risk), bool)
    keep[np.argsort(-risk, kind='stable')[:int(fraction*len(risk))]] = False
    return keep


def load_case(row):
    with np.load(row['path']) as z:
        return {k:z[k] for k in ('xy','uv','truth','x','rain','target','outlier')}


def wet_prediction(xy, uv, targets):
    if len(xy) == 1:
        return np.broadcast_to(uv, (len(targets), 2))
    model = OrdinaryKriging.fit(xy, uv, **FIT_SETTINGS)
    return model.predict(targets, chunk_size=SETTINGS['chunk_size'])[0]


def tune_case(task):
    row, fits = task
    z = load_case(row)
    targets = np.column_stack(np.nonzero(z['rain'] >= 1))[:,::-1]
    xy, uv = z['xy'], z['uv']
    reference = wet_prediction(xy, z['truth'], targets)
    scores, cache = {}, {}
    for name, fit in fits.items():
        scores[name] = []
        for fraction in FRACTIONS:
            keep = retain(z['x'], fit, fraction)
            key = keep.tobytes()
            if key not in cache:
                dense = wet_prediction(xy[keep], uv[keep], targets)
                cache[key] = float(np.sqrt(np.mean(np.sum((dense-reference)**2, axis=1))))
            scores[name].append(cache[key])
    return row['env'], scores


def calibrate(rows, pool):
    fits = fit_models([r for r in rows if r['block'] < 24])
    results = list(pool.map(tune_case, [(r,fits) for r in rows if r['block'] >= 24]))
    for name, fit in fits.items():
        by_env = [np.mean([s[name] for e,s in results if e == env],axis=0)
                  for env in sorted(set(e for e,_ in results))]
        curve = np.mean(by_env,axis=0)
        fit['tuning_rmse_km'] = curve.tolist()
        fit['reject'] = FRACTIONS[np.argmin(curve)]
    return fits


def evaluate_case(task):
    r, fits = task
    z = load_case(r)
    xy, uv, rain = z['xy'], z['uv'], z['rain']
    wet = rain >= 1
    targets = np.column_stack(np.nonzero(wet))[:,::-1]
    sparse = cKDTree(xy).query(targets)[0] > 10.
    ref = analyse(xy, z['truth'], rain.shape)
    np.testing.assert_allclose(ref[:,wet].T, wet_prediction(xy, z['truth'], targets), atol=1e-10)
    subsets = dict(all_lk=np.ones(len(xy),bool), ordinary=~z['outlier'])
    subsets.update({k:retain(z['x'], fit, fit['reject']) for k,fit in fits.items()})
    forecasts = dict(persistence=rain, reference=forecast(rain,ref))
    stats = {}
    for name, keep in subsets.items():
        if not keep.any():
            raise ValueError(f"No retained vectors: {r['case']} {name}")
        dense = analyse(xy[keep], uv[keep], rain.shape)
        squared = np.sum((dense[:,wet]-ref[:,wet])**2,axis=0)
        incomplete = ~np.isfinite(z['x']).all(axis=1)
        stats[name] = dict(rmse=float(np.sqrt(squared.mean())),
                sparse_rmse=float(np.sqrt(squared[sparse].mean())) if sparse.any() else None,
                retained=int(keep.sum()), incomplete_retained=int((keep & incomplete).sum()),
                incomplete_retained_vector_rmse=float(np.sqrt(np.mean(r['error'][keep & incomplete]**2)))
                        if (keep & incomplete).any() else None)
        forecasts[name] = forecast(rain,dense)
    common = np.isfinite(z['target']) & np.logical_and.reduce([np.isfinite(f) for f in forecasts.values()])
    counts = {name:{str(q):contingency(f,z['target'],common,q) for q in (1,5)} for name,f in forecasts.items()}
    return dict(case=r['case'], environment=r['env'], block=r['block'], vectors=len(xy), wet=int(wet.sum()),
                sparse_wet=int(sparse.sum()), common_csi_pixels=int(common.sum()), counts=counts, scores=stats,
                incomplete=int((~np.isfinite(z['x']).all(axis=1)).sum()),
                missing_by_feature=(~np.isfinite(z['x'])).sum(axis=0).tolist())


def summarise(rows, name):
    scores = [r['scores'][name] for r in rows]
    sparse = [s['sparse_rmse'] for s in scores if s['sparse_rmse'] is not None]
    result = dict(rmse=float(np.mean([s['rmse'] for s in scores])),
                  retention=float(np.mean([s['retained']/r['vectors'] for s,r in zip(scores,rows)])),
                  sparse_rmse=float(np.mean(sparse)) if sparse else None)
    for q in ('1','5'):
        counts = [r['counts'][name][q] for r in rows]
        h,m,f = (sum(c[k] for c in counts) for k in ('hits','misses','false_alarms'))
        result['csi_'+q] = h/(h+m+f) if h+m+f else None
    return result


def evaluate(workers):
    rows, inventory = [], []
    for env in STORMS:
        for block in range(32):
            case = case_name(env,block)
            path = ROOT / (case+'.npz')
            with np.load(path) as z:
                reasons = []
                if not len(z['xy']): reasons.append('no_tracks')
                if not z['valid_truth'].all() or not np.isfinite(z['truth']).all(): reasons.append('incomplete_truth')
                if not z['previous_count']: reasons.append('missing_previous_analysis')
                if not (z['rain']>=1).any(): reasons.append('empty_wet_mask')
                inventory.append(dict(case=case, exclusions=reasons, input_sha256=str(z['source_hash']),
                                      feature_sha256=digest(path), auckland_check_rows=int(z['overlap'])))
                if not reasons:
                    rows.append(dict(env=env,block=block,case=case,path=str(path),x=z['x'],
                                     error=np.linalg.norm(z['uv']-z['truth'],axis=1)))
    folds, scores = {}, []
    with ProcessPoolExecutor(workers) as pool:
        for env in STORMS:
            fits = calibrate([r for r in rows if r['env'] != env], pool)
            folds[env] = fits
            scores.extend(pool.map(evaluate_case, [(r,fits) for r in rows if r['env']==env]))
            print(f'Completed development storm {env}', flush=True)
        final = calibrate(rows,pool)
    models = ['all_lk','ordinary',*SETS]
    by_storm = {e:{m:summarise([r for r in scores if r['environment']==e],m) for m in models} for e in STORMS}
    mean = {m:{k:float(np.mean([by_storm[e][m][k] for e in STORMS])) for k in by_storm[0][m]} for m in models}
    incumbent = 'compact'
    decisions = []
    for challenger in list(SETS)[1:]:
        gain = 1-mean[challenger]['rmse']/mean[incumbent]['rmse']
        changes = []
        boot = []
        rng = np.random.default_rng(20261209)
        for e in STORMS:
            field = [r['scores'] for r in scores if r['environment']==e]
            delta = np.array([v[incumbent]['rmse']-v[challenger]['rmse'] for v in field])
            changes.append(float(delta.mean()))
            boot.append(rng.choice(delta, (10000,len(delta))).mean(axis=1))
        promote = bool(gain >= .05 and min(changes)>0)
        decisions.append(dict(incumbent=incumbent,challenger=challenger,relative_gain=gain,
                storm_rmse_gains=changes,paired_block_interval_km=np.quantile(np.mean(boot,axis=0),[.025,.975]).tolist(),
                promote=promote))
        if promote: incumbent = challenger
    return dict(folds=folds, final=final, selected=incumbent, decisions=decisions, by_storm=by_storm,
                equal_storm=mean, inventory=inventory, cases=scores, feature_order=NAMES,
                archive_manifest_sha256=digest(ARCHIVE/'experiment.json'),
                code_sha256={p.name:digest(p) for p in [Path(__file__),Path(__file__).with_name('lk_selection_features.py'),
                                                       Path(__file__).with_name('check_lk_selection_stages.py')]})


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=6)
    args = p.parse_args()
    result = evaluate(args.workers)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
