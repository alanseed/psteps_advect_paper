"""Inventory exact five-minute radar histories, freeze terciles, then score observed pairs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from pysteps_param import get_db, get_rainfield_np
from pysteps_param.advection import track_backward_lk
from pysteps_param.advection._sparse_lk import extract_sparse_vectors, resolved_lk_parameters
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk
from pysteps_param.transformer import DBTransformer

ROOT = Path.home() / 'data/alan/psteps_advect_data/runs/paper'
OUT = ROOT / 'lk_observed_replay_v1'
CHI = ROOT / 'lk_observed_chi30_v1/per_time.csv'
STEP = timedelta(minutes=5)


@lru_cache(maxsize=1)
def database():
    cv2.setNumThreads(1)
    return get_db(target_db='BOM')


@lru_cache(maxsize=6)
def rain(name):
    field, md = get_rainfield_np(database(), name, missing_as_nan=True)
    assert field.shape == (250, 250) and md['units'] in ('mm/h', 'mm h-1')
    return np.asarray(field, dtype=float)


@lru_cache(maxsize=3)
def track_counts(older, newer):
    settings = resolved_lk_parameters()
    settings['fd_kwargs']['max_corners'] = 1000
    pair = np.stack([rain(newer), rain(older)])
    tracks = extract_sparse_vectors(DBTransformer(threshold=1.).transform(pair), parameters=settings)
    return len(tracks.xy), int((~tracks.outlier_mask).sum())


def scan_catalogue(times):
    query = {'metadata.domain': 'syd_1km', 'metadata.product': 'qpe',
             'metadata.base_time': None, 'metadata.ensemble': None}
    projection = {'filename': 1, 'status': 1, 'payload_id': 1, 'metadata.source.source_valid_time': 1,
                  'metadata.source.sha256': 1, 'metadata.valid_time': 1, 'metadata.valid_fraction': 1}
    db = get_db(target_db='BOM')
    scans = {}
    for doc in db.field_catalogue.find(query, projection):
        md = doc['metadata']
        t = md['valid_time'].replace(tzinfo=timezone.utc)
        if t not in times:
            continue
        assert t not in scans
        src = md.get('source', {})
        scans[t] = dict(filename=doc['filename'], status=doc['status'], actual=src.get('source_valid_time'),
                        valid_fraction=md.get('valid_fraction'), sha256=src.get('sha256'),
                        payload_id=str(doc.get('payload_id', '')))
    db.client.close()
    return scans


def input_rows():
    df = pd.read_csv(CHI, keep_default_na=False)
    times = [
        datetime.fromisoformat(t) for t in df.valid_time_utc]
    scans = scan_catalogue({t + k * STEP for t in times for k in (-2, -1, 0, 1)})
    pd.DataFrame([dict(slot=t.isoformat(), **s) for t, s in sorted(scans.items())]).to_csv(OUT/'radar_sources.csv', index=False)
    result = []
    for r, t in zip(df.itertuples(), times):
        row = dict(storm_id=r.storm_id, case=r.case, issue_utc=r.valid_time_utc,
                   verifying_utc=(t+STEP).isoformat(), chi30=r.chi30, chi_reason=r.reason, input_reason='')
        reasons = []
        for key, k in [('history',-2), ('previous',-1), ('current',0), ('target',1)]:
            slot = t+k*STEP
            s = scans.get(slot, {})
            row[key] = s.get('filename', '')
            if s.get('status') not in ('data','zero') or not s.get('valid_fraction'):
                reasons.append(key+'_unavailable')
            elif not s['actual'] or datetime.fromisoformat(s['actual']) != slot:
                reasons.append(key+'_off_cadence')
        row['input_reason'] = '|'.join(reasons)
        result.append(row)
    return result


def inventory_batch(batch):
    for r in batch:
        r.update(previous_tracks=None, current_tracks=None, ordinary_tracks=None, eligibility=r['input_reason'])
        if r['eligibility']:
            continue
        r['previous_tracks'] = track_counts(r['history'], r['previous'])[0]
        r['current_tracks'], r['ordinary_tracks'] = track_counts(r['previous'], r['current'])
        if not r['previous_tracks']:
            r['eligibility'] = 'missing_all_track_history'
        elif not r['current_tracks']:
            r['eligibility'] = 'no_current_tracks'
        elif not r['ordinary_tracks']:
            r['eligibility'] = 'no_ordinary_tracks'
        else:
            r['eligibility'] = 'eligible'
    return batch


def atomic_csv(df, path):
    temp = path.with_suffix('.tmp')
    df.to_csv(temp, index=False)
    temp.replace(path)


def freeze(workers):
    rows = input_rows()
    with ProcessPoolExecutor(workers) as pool:
        batches = [rows[i:i+64] for i in range(0, len(rows), 64)]
        df = pd.DataFrame([r for b in pool.map(inventory_batch, batches) for r in b])
    calibration = df[(df.case=='') & (df.eligibility=='eligible') & (df.chi30!='')]
    edges = np.quantile(calibration.chi30.astype(float), [1/3, 2/3])
    df['stratum'] = ['undefined' if x=='' else ['slow','middle','fast'][np.searchsorted(edges,float(x))]
                     for x in df.chi30]
    atomic_csv(df, OUT/'issue_inventory.csv')
    record = dict(edges=edges.tolist(), calibration_times=len(calibration), calibration_storms=calibration.storm_id.nunique(),
                  chi_sha256=sha256(CHI.read_bytes()).hexdigest(),
                  inventory_sha256=sha256((OUT/'issue_inventory.csv').read_bytes()).hexdigest())
    (OUT/'freeze.json').write_text(json.dumps(record, indent=2)+'\n')


def analysis(older, newer, t, history=None):
    return track_backward_lk(rain(older), rain(newer), previous_valid_time=t-STEP,
                             valid_time=t, pixel_size_metres=1000, history=history)


def transport(field, displacement):
    yy, xx = np.indices(field.shape)
    dx, dy = displacement
    return map_coordinates(field, [yy+dy, xx+dx], order=1, mode='constant',
                           cval=np.nan, prefilter=False)


def counts(prediction, target, valid, threshold):
    observed = target[valid] >= threshold
    predicted = prediction[valid] >= threshold
    return (int((observed & predicted).sum()), int((observed & ~predicted).sum()),
            int((~observed & predicted).sum()))


def score_batch(job):
    batch_id, rows = job
    path = OUT/'checkpoints'/f'{batch_id:03d}.csv'
    if path.exists():
        assert pd.read_csv(path).issue_utc.tolist() == [r['issue_utc'] for r in rows]
        return
    history = None
    output = []
    for r in rows:
        t = datetime.fromisoformat(r['issue_utc'])
        if history is None or history.valid_time != t-STEP:
            history = analysis(r['history'], r['previous'], t-STEP).history
        a = analysis(r['previous'], r['current'], t, history)
        history = a.history
        assert a.selection_reason == 'frozen_rule' and len(a.tracks.xy) == int(float(r['current_tracks']))
        keep = ~a.tracks.outlier_mask
        assert int(keep.sum()) == int(float(r['ordinary_tracks']))
        if np.array_equal(keep, a.retained):
            ordinary = a.backward_displacement_km
        elif keep.all():
            ordinary = history.backward_displacement_km
        else:
            ordinary = interpolate_accepted_lk(a.tracks.xy[keep], (a.tracks.uv*1000/300)[keep],
                                               (250,250), pixel_size_metres=1000) * 300/1000
        forecasts = [transport(rain(r['current']), grid) for grid in (ordinary, a.backward_displacement_km)]
        target = rain(r['target'])
        valid = np.isfinite(target) & np.isfinite(forecasts[0]) & np.isfinite(forecasts[1])
        row = {k:r[k] for k in ('storm_id','case','issue_utc','verifying_utc','chi30','stratum')}
        row.update(common_pixels=int(valid.sum()), target_pixels=int(np.isfinite(target).sum()),
                   current_tracks=len(keep), ordinary_tracks=int(keep.sum()), selected_tracks=int(a.retained.sum()))
        for threshold in (1,5):
            for method, forecast in zip(('ordinary','selected'), forecasts):
                for metric, value in zip(('hits','misses','false_alarms'), counts(forecast,target,valid,threshold)):
                    row[f'{method}_{threshold}_{metric}'] = value
        output.append(row)
    atomic_csv(pd.DataFrame(output), path)


def aggregate(df):
    results = []
    for case in ['all', *df.case.unique()]:
        group = df if case == 'all' else df[df.case==case]
        for stratum in ['all','slow','middle','fast','undefined']:
            part = group if stratum=='all' else group[group.stratum==stratum]
            for threshold in (1,5):
                row = dict(case=case, stratum=stratum, threshold_mm_h=threshold, pairs=len(part),
                           common_pixels=int(part.common_pixels.sum()))
                for method in ('ordinary','selected'):
                    h,m,f = (int(part[f'{method}_{threshold}_{key}'].sum()) for key in ('hits','misses','false_alarms'))
                    row.update({f'{method}_hits':h, f'{method}_misses':m, f'{method}_false_alarms':f,
                                f'{method}_csi':h/(h+m+f) if h+m+f else np.nan})
                row['delta_csi'] = row['selected_csi']-row['ordinary_csi']
                results.append(row)
    return pd.DataFrame(results)


def score(workers):
    path = OUT/'issue_inventory.csv'
    assert sha256(path.read_bytes()).hexdigest() == json.loads((OUT/'freeze.json').read_text())['inventory_sha256']
    inventory = pd.read_csv(path, keep_default_na=False)
    eligible = inventory[(inventory.case!='') & (inventory.eligibility=='eligible')]
    jobs = []
    for _, group in eligible.groupby('case',sort=False):
        rows = group.to_dict('records')
        jobs.extend([rows[i:i+12] for i in range(0,len(rows),12)])
    (OUT/'checkpoints').mkdir(exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(score_batch, enumerate(jobs)))
    df = pd.concat([pd.read_csv(OUT/'checkpoints'/f'{i:03d}.csv') for i in range(len(jobs))], ignore_index=True)
    assert df.issue_utc.tolist()==eligible.issue_utc.tolist()
    atomic_csv(df, OUT/'per_issue_counts.csv')
    scores = aggregate(df[df.common_pixels>0])
    atomic_csv(scores, OUT/'scores.csv')
    cases = scores[scores.case != 'all']
    equal = cases.groupby(['stratum','threshold_mm_h'], as_index=False).agg(
        pairs=('pairs','sum'), contributing_cases=('delta_csi','count'),
        ordinary_csi=('ordinary_csi','mean'), selected_csi=('selected_csi','mean'),
        delta_csi=('delta_csi','mean'))
    atomic_csv(equal, OUT/'equal_storm_scores.csv')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['freeze','score'])
    parser.add_argument('--workers', type=int, default=12)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    if args.stage == 'freeze':
        freeze(args.workers)
    else:
        score(args.workers)
