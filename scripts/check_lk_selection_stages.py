"""Inventory corrected Sydney E2/E5 products and replay a development construction case."""
import argparse
from collections import Counter
from hashlib import sha256
import inspect
import json
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import map_coordinates

from psteps_advect.corrected_pilots import load_e5, observe
from pysteps_param import gen_calibrated_stoch_field
from pysteps_param.steps_params import StepsParameters
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk, matern_ok_parameters
from pysteps_param.advection.classified import ClassifiedAdvection

ARCHIVE = Path.home() / 'data/alan/psteps_advect_data/runs/paper/rainfall_observation/corrected_main_v1'
CASE = 'e0_m000_b2.7_a0.75_median'
KM_PER_PIXEL = 1.
SECONDS = 300.


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inventory(root, config):
    rows = []
    expected = set()
    for job in config['jobs']:
        block = read(root / 'blocks' / (job['block_id'] + '.json'))
        expected.update(block['files'])
    actual = {str(p.relative_to(root)) for p in (root / 'pairs').glob('*/*') if p.is_file()}
    if expected != actual:
        raise ValueError(f'Manifest differences: {len(expected - actual)} absent, {len(actual - expected)} extra')
    for env in config['environments']:
        jobs = [j for j in config['jobs'] if j['environment'] == env['environment']]
        counts = Counter()
        # One preselected evolving condition per development block; transfer outcomes stay sealed.
        if env['split'] == 'development':
            for job in jobs:
                path = root / 'pairs/e5' / (job['block_id'] + '_b2.7_a0.75_median_evolving.npz')
                with np.load(path) as z:
                    before, after = z['rain_before_mm_h'], z['rain_after_mm_h']
                    valid = np.isfinite(before) & np.isfinite(after)
                    counts['pairs_read'] += 1
                    counts['valid_pixel_pairs'] += int(valid.sum())
                    for q in (1, 5):
                        a, b = before >= q, after >= q
                        counts[f'wet_pixels_{q}'] += int((valid & b).sum())
                        changed = int((valid & (a != b)).sum())
                        counts[f'changed_pixels_{q}'] += changed
                        counts[f'pairs_with_change_{q}'] += int(changed > 0)
        rows.append(dict(environment=env['environment'], storm=env['storm_id'], split=env['split'],
                         source_time_utc=env['source_time_utc'], blocks=len(jobs), coverage=dict(counts)))
    return dict(archive=str(root), manifest_sha256=digest(root/'experiment.json'),
                blocks=len(config['jobs']), pairs={s:len(list((root/'pairs'/s).glob('*.npz'))) for s in ('e2','e5')},
                manifest_files_matched=len(actual), environments=rows)


def replay(root, config, case=CASE, *, extra_updates=0):
    block_id = "_".join(case.split("_")[:2])
    env_id = int(case.split("_")[0][1:])
    rate = case.split("_")[-1]
    block = read(root/'blocks'/(block_id+'.json'))
    path = root/'pairs/e5'/(case+'_evolving.npz')
    assert digest(path) == block['files'][str(path.relative_to(root))]
    g = load_e5(root, config)
    env = next(e for e in config['environments'] if e['environment'] == env_id)
    params = g.parameters(env['rain_parameters'], config['rates'][rate])
    base = StepsParameters(metadata={'experiment':'corrected_E5'}, **env['rain_parameters'])
    rng = np.random.default_rng(block['generation']['innovation_seed'])
    band = g.filter_gaussian((250,250), 7)
    frames = []
    with np.load(path) as z:
        initial = g.decomposition_fft(z['initial_observed_dbr'], band, compute_stats=True, normalize=True)
        history = [initial, initial]
        flow = z['prescribed_velocity'] * (SECONDS / 1000)
        coords = g.shared_utils.prepare_advection_coordinates(flow, 2)
        backward = z['backward_displacement']
        yy, xx = np.indices(backward.shape[1:])
        np.testing.assert_allclose(coords[1], [yy+backward[1], xx+backward[0]], atol=1e-10, rtol=0)
        valid = z['declared_after_available']
        updates = block['generation']['sequences'][case]['updates']
        assert [s['step'] for s in updates] == list(range(1, 14))
        for index in range(1, 14 + extra_updates):
            noise = gen_calibrated_stoch_field(base, 250, 250, 1., 15., 0., rng=rng, zerovalue=-.1).field
            field, nxt = g.advance(history, flow, params, band, noise, coords)
            if index <= 13:
                assert sha256(field.tobytes()).hexdigest() == updates[index-1]['internal_sha256']
            history = [nxt, history[0]]
            if index >= 10:
                frames.append(observe(field, available=valid))
            if index == 12:
                np.testing.assert_equal(observe(field)['rain_mm_h'], z['rain_before_mm_h'])
        np.testing.assert_equal(frames[3]['rain_mm_h'], z['rain_after_mm_h'])
    return frames, backward, digest(path)


def analyse(xy, displacements, shape):
    dense = interpolate_accepted_lk(xy, displacements*1000*KM_PER_PIXEL/SECONDS,
                                    shape, pixel_size_metres=1000*KM_PER_PIXEL)
    if dense is None:
        raise ValueError('no LK vectors')
    return dense * SECONDS / 1000  # km per interval


def sample(grid, xy):
    return np.column_stack([map_coordinates(a, xy.T[::-1], order=1, mode='constant',
                                            cval=np.nan, prefilter=False) for a in grid])


def forecast(rain, backward_km):
    yy, xx = np.indices(rain.shape)
    dx, dy = backward_km / KM_PER_PIXEL
    return map_coordinates(rain, [yy+dy, xx+dx], order=1, mode='constant',
                           cval=np.nan, prefilter=False)


def contingency(prediction, target, valid, threshold):
    a, b = prediction[valid] >= threshold, target[valid] >= threshold
    h, m, f = [int(v.sum()) for v in (a & b, ~a & b, a & ~b)]
    assert h+m+f == np.count_nonzero(a | b)
    assert h+m == np.count_nonzero(b)
    return dict(hits=h, misses=m, false_alarms=f, csi=h/(h+m+f) if h+m+f else None)


def rmse(analysis, reference, valid):
    return float(np.sqrt(np.sum((analysis[:,valid]-reference[:,valid])**2, axis=0).mean()))


def translation(settings):
    # Independent integer slicing supplies the expected motion and verifying image.
    rng = np.random.default_rng(19)
    from scipy.ndimage import gaussian_filter
    before = gaussian_filter(rng.normal(size=(128,128)), 1.4)
    before = np.where(before > 0, 4+10*before, 0.)
    truth = np.full_like(before, np.nan)
    truth[:-2,3:] = before[2:,:-3]
    xy = np.array([[30,30],[70,70],[50,80]])
    d = np.tile([-3.,2.], (len(xy),1))
    dense = analyse(xy, d, before.shape)
    np.testing.assert_allclose(dense, np.broadcast_to(d[0,:,None,None], dense.shape), atol=1e-13)
    predicted = forecast(before, dense)
    np.testing.assert_allclose(predicted, truth, rtol=0, atol=1e-13, equal_nan=True)
    pair = [np.where(a>0, 10*np.log10(np.maximum(a,1)), -.1) for a in (truth,before)]
    pair[0][~np.isfinite(truth)] = np.nan
    sparse = extract_sparse_vectors(np.stack(pair), parameters=settings)
    median = np.median(sparse.uv, axis=0)
    np.testing.assert_allclose(median, d[0], atol=.05)
    return dict(backward_xy_pixels=d[0].tolist(), tracked=len(sparse.xy), median_lk_xy=median.tolist(),
                valid=int(np.isfinite(truth).sum()), csi=contingency(predicted, truth, np.isfinite(truth), 1))


def construction(root, config):
    frames, backward, payload_hash = replay(root, config)
    fields = [f['rain_mm_h'] for f in frames]
    shape = fields[0].shape
    prior, current = [extract_sparse_vectors(np.stack([frames[t]['dbr'], frames[t-1]['dbr']]),
                       parameters=config['lk_parameters']) for t in (1,2)]
    # All successful tracks, including flagged local outliers.
    xy = current.xy
    truth = sample(backward, xy)
    assert np.isfinite(truth).all()
    valid_map = frames[2]['available']
    assert np.all(sample(valid_map[None].astype(float), xy) >= 1.-1e-10)
    reference = analyse(xy, truth, shape)
    raw = analyse(xy, current.uv, shape)
    previous = analyse(prior.xy, prior.uv, shape)
    previous_at_xy = sample(previous, xy)
    innovation = np.linalg.norm(current.uv*KM_PER_PIXEL-previous_at_xy, axis=1)
    assert np.isfinite(innovation).all()
    assert len(previous_at_xy) == len(xy)
    rain = fields[2]
    mask = np.isfinite(rain) & (rain >= 1)
    exact = rmse(analyse(xy, truth.copy(), shape), reference, mask)
    assert exact == 0.
    forecasts = dict(persistence=rain, all_lk=forecast(rain, raw), reference=forecast(rain, reference))
    target = fields[3]
    valid = np.isfinite(target) & np.logical_and.reduce([np.isfinite(v) for v in forecasts.values()])
    assert (valid & (rain<1)).any()
    axis = np.arange(shape[0]) * KM_PER_PIXEL * 1000
    classifier = ClassifiedAdvection.lk_classify_v1()
    diagnostics = classifier.diagnostics(rain, fields[1], timestep_seconds=SECONDS,
                                        x_metres=axis, y_metres=axis)
    feature_xy = diagnostics.lk_vectors.xy_pixels
    candidate_origins = {tuple(p) for p in xy}
    feature_matches = sum(tuple(p) in candidate_origins for p in feature_xy)
    feature_counts = {k:int(np.isfinite(v).sum()) for k,v in diagnostics.classification.features.items()}
    scores = {name:{str(q):contingency(v,target,valid,q) for q in (1,5)} for name,v in forecasts.items()}
    return dict(case=CASE, payload_sha256=payload_hash, replayed_updates=13, frame_steps=[10,11,12,13],
                portable_extractor_rows=len(feature_xy), matching_origins=feature_matches, finite_features=feature_counts,
                tracked=len(xy), previous_tracked=len(prior.xy), flagged_outliers=int(current.outlier_mask.sum()),
                observed_truth_locations=len(truth), previous_samples=len(innovation), median_temporal_departure_km=float(np.median(innovation)),
                wet_pixels=int(mask.sum()), grid_pixels=int(mask.size), common_csi_pixels=int(valid.sum()),
                valid_rain_pixels=[int(np.isfinite(a).sum()) for a in fields], exact_rmse_km=exact,
                all_lk_rmse_km=rmse(raw,reference,mask), forecasts=scores, interpolation=matern_ok_parameters(),
                translation=translation(config['lk_parameters']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    cv2.setNumThreads(1)
    config = read(ARCHIVE/'experiment.json')
    results = dict(inventory=inventory(ARCHIVE, config), construction=construction(ARCHIVE, config))
    results['sources'] = {str(p):digest(p) for p in sorted({Path(inspect.getfile(f)) for f in
        (load_e5, observe, extract_sparse_vectors, interpolate_accepted_lk, ClassifiedAdvection, gen_calibrated_stoch_field)})}
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
