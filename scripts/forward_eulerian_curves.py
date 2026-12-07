"""Estimate Sydney wet-endpoint temporal semivariograms from frozen forward OK fields."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import timedelta
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

from bson import decode_all
import gridfs
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pysteps_param import get_db, get_rainfield_np, make_nc_name

ROOT = Path(__file__).resolve().parents[1]
ARCH = Path.home() / 'data/alan/psteps_advect_data/runs/motion_reconstruction/syd_2025_matern_ok_motion_v1'
OUT = ROOT / 'results/forward_eulerian_v1'
STEP = timedelta(minutes=5)
SHAPE = (250, 250)
GROUPS = ['endpoints', 'continuous', 'distance_0_10', 'distance_10_25', 'distance_over25', 'fixed_cohort']
STATS = ['time_pairs', 'wet_cell_pairs', 'gamma_u', 'gamma_v', 'centred_u', 'centred_v',
         'actual_lag_min_seconds', 'actual_lag_max_seconds']
SEED = 20261207


def digest(raw):
    return sha256(raw).hexdigest()


def checked_arrays(path, checksum):
    raw = path.read_bytes()
    assert digest(raw) == checksum, path
    return np.load(BytesIO(raw), allow_pickle=False)


def moments(delta):
    # delta is in native hundredths of a metre per second.
    return np.r_[np.square(delta).mean(axis=1), delta.var(axis=1)] * 0.00005


def analyse(task):
    storm, records, signature = task
    dest = OUT / 'storms' / f'{storm}.npz'
    if dest.exists():
        with np.load(dest) as z:
            assert z['signature'].item() == signature
        return storm
    db = get_db(target_db='BOM')
    research = db.client.BOM_advection
    fs = gridfs.GridFS(research, collection='sparse_oflow')
    pairs = {p['_id']: p for p in research.pairs.find({
        'run_id': 'syd_2025_fixed_lk_v1', 'storm_id': storm
    }, {'inputs': 1, 'valid_time': 1, 'payload_id': 1, 'payload_sha256': 1, 'actual_times': 1})}
    by_time = {r['metadata']['valid_time'] - STEP: r for r in records}
    assert len(by_time) == len(records)
    expected_inputs = {}
    for p in pairs.values():
        for rec in p['inputs'].values():
            if rec:
                identity = (rec['status'], rec.get('payload_id'), rec['metadata'].get('source', {}).get('sha256'))
                assert expected_inputs.setdefault(rec['filename'], identity) == identity

    @lru_cache(maxsize=16)
    def rain(t):
        name = make_nc_name('syd_1km', 'qpe', t, None, None)
        rec = db.field_catalogue.find_one({'filename': name}, {'status': 1, 'payload_id': 1, 'metadata.source.sha256': 1})
        if name in expected_inputs:
            assert rec and (rec['status'], rec.get('payload_id'), rec['metadata'].get('source', {}).get('sha256')) == expected_inputs[name]
        if not rec or rec['status'] not in ('data', 'zero'):
            return np.zeros(SHAPE, bool), np.zeros(SHAPE, bool)
        values, md = get_rainfield_np(db, name, missing_as_nan=True)
        assert values.shape == SHAPE and md['units'] == 'mm/h'
        return values > 1., np.isfinite(values)

    def load_frame(t, record):
        md = record['metadata']
        key = str(record['_id'])
        cp = json.loads((ARCH / 'checkpoints' / f'{key}.json').read_text())
        assert cp['filename'] == record['filename'] and cp['status'] == 'data'
        p = pairs[md['research_reference']['pair_id']]
        assert p['inputs']['previous']['metadata']['valid_time'] == t
        assert p['inputs']['current']['metadata']['valid_time'] == p['valid_time'] == t + STEP
        assert md['actual_times'] == p['actual_times']
        assert md['coordinate_convention'] == 'x_column_y_row; rows_increase_projected_y'
        assert md['component_order'] == ['x', 'y'] and md['scale_factor'] == .01
        with checked_arrays(ARCH / 'fields' / f'{key}.npz', cp['field_sha256']) as z:
            field = z['oflow']
        assert field.shape == (2, *SHAPE) and field.dtype == np.int16 and field.min() > -32768
        raw = fs.get(p['payload_id']).read()
        assert digest(raw) == cp['sparse_payload_sha256'] == p['payload_sha256']
        with np.load(BytesIO(raw)) as z:
            xy = z['xy'][~z['outlier_mask']]
        assert len(xy) == cp['accepted_vectors']
        wet = rain(t)[0] & rain(t + STEP)[1]
        row, col = np.nonzero(wet)
        band = np.zeros(SHAPE, np.uint8)
        if row.size:
            distance = cKDTree(xy).query(np.column_stack((col, row)))[0]
            band[row, col] = 1 + np.searchsorted([10., 25.], distance)
        return field, band, md['actual_times']['previous']

    acc = np.zeros((12, len(GROUPS), len(STATS)), float)
    acc[:, :, -2] = np.inf
    acc[:, :, -1] = -np.inf
    history = {}
    min_time = min(by_time)
    for t, rec in sorted(by_time.items()):
        history = {k: v for k, v in history.items() if t-k <= STEP*12}
        if rec['status'] != 'data':
            continue
        field, band, actual = load_frame(t, rec)
        history[t] = field, band, actual
        fixed = band > 0
        for k in range(1, 13):
            prior = history.get(t - STEP*k)
            if prior is None:
                fixed[:] = False
                break
            fixed &= prior[1] > 0
        continuous = band > 0
        for k in range(1, 13):
            prev_t = t - k*STEP
            continuous &= rain(prev_t)[0] if prev_t >= min_time else False
            if prev_t not in history:
                continue
            old, prior_band, prior_actual = history[prev_t]
            row, col = np.nonzero((prior_band > 0) & (band > 0))
            if not row.size:
                continue
            delta = field[:, row, col].astype(float) - old[:, row, col]
            level = np.maximum(band[row, col], prior_band[row, col])
            selections = (slice(None), continuous[row, col], level == 1, level == 2, level == 3, fixed[row, col])
            lag = (actual - prior_actual).total_seconds()
            for i, selection in enumerate(selections):
                data = delta[:, selection]
                if data.shape[1]:
                    a = acc[k-1, i]
                    a[0] += 1
                    a[1] += data.shape[1]
                    a[2:6] += moments(data)
                    a[6] = min(a[6], lag)
                    a[7] = max(a[7], lag)
    tmp = dest.with_suffix('.tmp.npz')
    np.savez(tmp, stats=acc, signature=signature, records=len(records),
             available=sum(r['status'] == 'data' for r in records))
    tmp.replace(dest)
    return storm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=10)
    args = parser.parse_args()
    (OUT/'storms').mkdir(exist_ok=True, parents=True)
    manifest = json.loads((ARCH/'manifest.json').read_text())
    raw = (ARCH/'source_catalogue.bson').read_bytes()
    assert digest(raw) == manifest['source_catalogue_sha256']
    source = Path(__file__).read_bytes()
    signature = digest(source + (ARCH/'manifest.json').read_bytes())
    tasks = defaultdict(list)
    for rec in decode_all(raw):
        tasks[rec['metadata']['archive']['storm_id']].append(rec)
    assert len(tasks) == 107
    with ProcessPoolExecutor(args.workers) as pool:
        for i, storm in enumerate(pool.map(analyse, [(s, rs, signature) for s, rs in tasks.items()]), 1):
            print(i, storm, flush=True)


if __name__ == '__main__':
    main()
