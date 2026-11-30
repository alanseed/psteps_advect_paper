"""File-only, paired synthetic LK perimeter proof of concept.

Run with the bom_cases interpreter and PYTHONPATH=src. The database is read
only during selection; subsequent execution uses checksummed local snapshots.
"""
import argparse
import csv
from datetime import datetime, timezone
from io import BytesIO
import inspect
import json
from pathlib import Path
import shutil

import bson
import cv2
import numpy as np
from scipy.ndimage import binary_erosion, distance_transform_edt, map_coordinates
from scipy.spatial import cKDTree
from pysteps import extrapolation
from pysteps.tracking.lucaskanade import track_features
from pysteps_param import gen_calibrated_stoch_field, get_db
from pysteps_param.steps_params import StepsParameters
from pysteps_param.advection.sparse import extract_sparse_vectors, prepare_lk_images
from pysteps_param_bom_cases.event_lk import research_lk_parameters

from .cases_io import atomic_json, digest
from .e2_sources import checksum, serial
from .e2_numerics import power_law_motion, invert_map
from .e2_backward import endpoint_clearance

RUNS = Path.home()/'data/alan/psteps_advect_data/runs'
CHAR = RUNS/'paper/event_characterisation/syd_2025_characterisation_v1'
MOTION = RUNS/'motion_reconstruction/syd_2025_matern_ok_motion_v1'
MOMENTS = Path('/home/alanseed/alan/psteps_advect_paper/results/ok_motion_moments_20261129T025620Z')
ROOT = Path(__file__).resolve().parents[2]


def preprocess(rain, threshold, contrast):
    """Rain is mm/h; preserve NaNs, use strict retained-rain > threshold."""
    rain = np.asarray(rain, float)
    out = np.full(rain.shape, 10*np.log10(threshold)-contrast)
    wet = rain > threshold
    out[wet] = 10*np.log10(rain[wet])
    out[~np.isfinite(rain)] = np.nan
    return out


def perimeter_distance(rain, threshold):
    """Distance to retained-side 8-neighbour contour pixels, no mask boundary."""
    finite = np.isfinite(rain)
    wet = finite & (rain > threshold)
    contour = wet & ~binary_erosion(wet, structure=np.ones((3, 3)), border_value=1)
    contour &= binary_erosion(finite, structure=np.ones((3, 3)), border_value=0)
    return distance_transform_edt(~contour) if contour.any() else np.full(rain.shape, np.inf)


def at(image, xy, order=1):
    return map_coordinates(np.asarray(image, float), [xy[:, 1], xy[:, 0]],
                           order=order, mode='constant', cval=np.nan, prefilter=False)


def nearest(reference, xy):
    return cKDTree(reference).query(xy)[0] if len(reference) else np.full(len(xy), np.inf)


def boxes(xy):
    # Domain lower edge is -0.5 in source pixel-centre coordinates.
    return set(map(tuple, np.floor((xy+.5)/10).astype(int)))


def metrics(error):
    if not len(error):
        return dict(n=0, rmse_m_s=None, median_m_s=None, p90_m_s=None)
    endpoint = np.linalg.norm(error, axis=1)
    return dict(n=len(error), rmse_m_s=float(np.sqrt(np.mean(endpoint**2))),
                median_m_s=float(np.median(endpoint)), p90_m_s=float(np.quantile(endpoint, .9)))


def idw(xy, uv, query):
    if not len(query):
        return np.empty((0, 2))
    if not len(xy):
        return np.full((len(query), 2), np.nan)
    d, ix = cKDTree(xy).query(query, k=min(8, len(xy)))
    d, ix = d.reshape(len(query), -1), ix.reshape(len(query), -1)
    w = np.maximum(d, 1e-6)**-1.25
    return (uv[ix]*w[..., None]).sum(axis=1)/w.sum(axis=1)[:, None]


def select(output, members=16):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    with (MOMENTS/'per_field.csv').open() as h:
        motion_rows = {r['filename']: r for r in csv.DictReader(h)}
    records = [json.loads(line) for line in (CHAR/'per_time.jsonl').read_text().splitlines()]
    names = ['latent_mean_db', 'latent_stdev_db', 'rain_fraction']
    eligible = [r for r in records if all(r.get('rainfall', {}).get(k) is not None
                and np.isfinite(r['rainfall'][k]) for k in names)
                and r.get('rainfall_spectrum_status') == 'available']
    values = np.array([[r['rainfall'][k] for k in names] for r in eligible])
    q = np.quantile(values, [1/3, .5, 2/3], axis=0)
    candidates = []
    for r, v in zip(eligible, values):
        filename = 'syd_1km_qpe_'+r['valid_time'].replace(' ', 'T')+'.nc'
        if np.all((v >= q[0]) & (v <= q[2])) and filename in motion_rows:
            score = float(np.mean(((v-q[1])/(q[2]-q[0]))**2))
            candidates.append((score, r['valid_time'], r, motion_rows[filename]))
    if not candidates:
        raise ValueError('No jointly middle-tercile field with available dense motion')
    score, _, record, moments = min(candidates, key=lambda r: (r[0], r[1]))
    db = get_db(target_db='BOM_advection')
    field = db.field_parameters.find_one({'_id': bson.ObjectId(record['rainfall_parameter_id'])})
    if digest(field) != record['rainfall_parameter_sha256']:
        raise ValueError('Live BOM parameter record differs from E1 snapshot')
    cp = json.loads((MOTION/'checkpoints'/f'{moments["key"]}.json').read_text())
    raw = (MOTION/'fields'/f'{moments["key"]}.npz').read_bytes()
    assert checksum(MOTION/'fields'/f'{moments["key"]}.npz') == cp['field_sha256']
    with np.load(BytesIO(raw), allow_pickle=False) as z:
        dense = z['oflow'].astype(float)*.01
    mean, sd = dense.mean(axis=(1, 2)), dense.std(axis=(1, 2), ddof=0)
    np.testing.assert_allclose([*mean, *sd], [float(moments[k]) for k in ['mean_u', 'mean_v', 'sd_u', 'sd_v']], atol=1e-12)
    (output/'selected_field.bson').write_bytes(bson.BSON.encode(field))
    (output/'observed_dense_motion.npz').write_bytes(raw)
    atomic_json(output/'selected_characterisation.json', record)
    atomic_json(output/'selection_candidates.json', dict(descriptors=names,
        tercile_lower=q[0].tolist(), medians=q[1].tolist(), tercile_upper=q[2].tolist(),
        population=len(eligible), candidates=len(candidates),
        ranking='Mean squared distance from marginal medians, scaled by middle-tercile widths',
        selected_score=score, candidate_scores=[dict(score=s, time=t, parameter_id=r['rainfall_parameter_id']) for s,t,r,m in candidates]))
    settings = dict(schema=1, created_utc=datetime.now(timezone.utc).isoformat(),
        source_time_utc=record['valid_time']+' UTC', source_filename=moments['filename'],
        source_parameter_id=str(field['_id']), storm_id=record['storm_id'],
        source_motion_key=moments['key'], source_motion_sha256=cp['field_sha256'],
        source_field_sha256=digest(field),
        source_files={str(p): checksum(p) for p in [CHAR/'per_time.jsonl', MOMENTS/'per_field.csv', MOTION/'manifest.json']},
        rain_parameters=dict(mean_db=field['latent_mean_db'], stdev_db=field['latent_stdev_db'],
            rain_fraction=field['rain_fraction'], beta_1=field['beta_1'], beta_2=field['beta_2']),
        scale_break_km=field['scale_break_km'], mean_velocity_m_s=mean, sd_velocity_m_s=sd,
        motion_beta=2.5, shape=[250,250], pixel_metres=1000., interval_seconds=300.,
        thresholds_mm_h=[1.,2.,5.], contrasts_dbr=[.1,3.,10.], members=members,
        seed=2026120101, lk_parameters=research_lk_parameters(),
        transport='Native semi-Lagrangian rain-rate transport, n_iter=1, bilinear, NaN inflow, no evolution or wrapping',
        truth='Forward finite-interval displacement from inversion of saved backward renderer map; no velocity-times-dt approximation',
        boundary_buffer_pixels=20., perimeter_band_pixels=2., novelty_radius_pixels=2.,
        attribution='Contrast-induced perimeter candidates: accepted eligible points within 2 pixels of threshold contour and >2 pixels from weak-contrast accepted eligible points at SAME threshold. Operational attribution, not proof of exclusive boundary causation.',
        information='New 10-km boxes, nearest-control distance, and error versus fixed IDW prediction from weak-contrast control at gained locations. No dense reconstruction validation.',
        units='Velocity/error m/s; source x/y pixels with ascending array y; spacing 1 km; population SD ddof=0')
    atomic_json(output/'experiment.json', serial(settings))
    print(json.dumps(serial(settings), indent=2), flush=True)
    return settings


def identity(output):
    import pysteps_param.advection._sparse_lk as core
    import pysteps_param.stochastic_generator as generator
    from pysteps.feature.shitomasi import detection
    from pysteps.utils.images import morph_opening
    from pysteps.utils.cleansing import detect_outliers
    from importlib.metadata import version
    functions = [core, generator, track_features, detection, morph_opening, detect_outliers,
                 StepsParameters, extrapolation.get_method('semilagrangian'), power_law_motion, endpoint_clearance,
                 research_lk_parameters, digest, checksum, serial]
    paths = sorted({Path(inspect.getfile(f)).resolve() for f in functions} | {Path(__file__).resolve()})
    sources = {str(p): checksum(p) for p in paths}
    state = dict(sources=sources, config_sha256=checksum(output/'experiment.json'),
                 packages={p: version(p) for p in ['numpy','scipy','pysteps','pysteps-param','opencv-python']},
                 inputs={p.name: checksum(p) for p in [output/'selected_field.bson', output/'observed_dense_motion.npz', output/'selection_candidates.json', output/'selected_characterisation.json']})
    path = output/'execution.json'
    if path.exists():
        assert json.loads(path.read_text()) == state, 'Source/config/input change requires a new archive'
    else:
        folder = output/'frozen_source'; folder.mkdir()
        for i, p in enumerate(paths):
            shutil.copyfile(p, folder/f'{i:02d}_{p.name}')
        atomic_json(path, state)


def generate(c, member):
    seeds = np.random.SeedSequence([c['seed'], member]).generate_state(2).tolist()
    generated = gen_calibrated_stoch_field(StepsParameters(metadata={'experiment':'perimeter'}, **c['rain_parameters']),
        250, 250, 1., c['scale_break_km'], 0., rng=np.random.default_rng(seeds[0]), zerovalue=-.1)
    raw = generated.field
    # Generator's <=0 dBR values encode dry rain; never exponentiate that sentinel.
    rain = np.where(raw > 0, 10**(raw/10), 0.)
    motion = power_law_motion(c['motion_beta'], c['mean_velocity_m_s'], c['sd_velocity_m_s'], seeds[1])
    after, backward = extrapolation.get_method('semilagrangian')(rain, motion*.3, 1,
        outval=np.nan, return_displacement=True, n_iter=1, interp_order=1, map_coordinates_mode='constant')
    return dict(before_mm_h=rain, after_mm_h=after[0], backward=backward, motion_m_s=motion, raw_generator_dbr=raw,
                seeds=np.array(seeds), generation_distance=np.array(generated.distance),
                generation_attempts=np.array(generated.attempts), generation_tolerance=np.array(generated.tolerance_achieved))


def evaluate(data, c, threshold, contrast):
    before, after = data['before_mm_h'], data['after_mm_h']
    images = np.stack([preprocess(before, threshold, contrast), preprocess(after, threshold, contrast)])
    sparse = extract_sparse_vectors(images, parameters=c['lk_parameters'])
    xy = sparse.xy.astype(float)
    truth, info = invert_map(data['backward'], xy)
    if info['failed'].any():
        raise ValueError('Unconverged interior transport-map inversion')
    clearance = np.column_stack([endpoint_clearance(np.isfinite(before), xy),
                                 endpoint_clearance(np.isfinite(after), xy+sparse.uv),
                                 endpoint_clearance(np.isfinite(after), xy+truth)])
    eligible = (~sparse.outlier_mask & info['converged'] &
                (clearance >= c['boundary_buffer_pixels']).all(axis=1))
    error = (sparse.uv-truth)/.3
    distance = at(perimeter_distance(before, threshold), xy)
    perimeter = distance <= c['perimeter_band_pixels']
    detected_perimeter = at(perimeter_distance(before, threshold), sparse.detected_xy) <= c['perimeter_band_pixels']
    return dict(xy=xy, uv=sparse.uv, truth_pixels=truth, error_m_s=error,
                outlier=sparse.outlier_mask, eligible=eligible, perimeter=perimeter,
                perimeter_distance_pixels=distance, detected_xy=sparse.detected_xy,
                detected_perimeter=detected_perimeter, clearance_pixels=clearance)


def compare(result, control, baseline, c, data, threshold):
    use = result['eligible']; xy = result['xy']
    ref = control['xy'][control['eligible']]
    base = baseline['xy'][baseline['eligible']]
    distance = nearest(ref, xy)
    gained = use & result['perimeter'] & (distance > c['novelty_radius_pixels'])
    result['gained_perimeter'] = gained
    result['distance_to_control_pixels'] = distance
    result['new_vs_original_baseline'] = use & (nearest(base, xy) > c['novelty_radius_pixels'])
    ids = np.flatnonzero(gained)
    truth = result['truth_pixels'][ids]/.3
    prediction = idw(ref, control['uv'][control['eligible']]/.3, xy[ids])
    result['gained_control_idw_error_m_s'] = prediction-truth
    # Track the SAME new points on weak-contrast images: detector selection and
    # changes in tracking accuracy are distinct effects. No outlier rerun here.
    weak = np.stack([preprocess(data['before_mm_h'], threshold, .1), preprocess(data['after_mm_h'], threshold, .1)])
    prepared = prepare_lk_images(weak, parameters=c['lk_parameters'])
    cx, cuv = track_features(*prepared, xy[ids].astype('f4'), **c['lk_parameters']['lk_kwargs']) if len(ids) else (np.empty((0,2)), np.empty((0,2)))
    lookup = {tuple(p): i for i,p in enumerate(xy[ids])}
    matched = np.array([lookup[tuple(p)] for p in cx], int)
    counter_error = (cuv-result['truth_pixels'][ids[matched]])/.3
    result['counterfactual_xy'] = cx
    result['counterfactual_error_m_s'] = counter_error
    row = dict(**metrics(result['error_m_s'][use]), detected=len(result['detected_xy']),
        detected_perimeter=int(result['detected_perimeter'].sum()), tracked=len(xy),
        accepted=int((~result['outlier']).sum()), eligible=int(use.sum()),
        perimeter_eligible=int((use & result['perimeter']).sum()),
        gained_perimeter=int(gained.sum()), occupied_boxes=len(boxes(xy[use])),
        added_boxes_vs_control=len(boxes(xy[use])-boxes(ref)),
        lost_boxes_vs_control=len(boxes(ref)-boxes(xy[use])),
        gained_perimeter_new_boxes=len(boxes(xy[gained])-boxes(ref)),
        added_boxes_vs_original=len(boxes(xy[use])-boxes(base)),
        control_tracks_lost=int((nearest(xy[use], ref) > c['novelty_radius_pixels']).sum()),
        gained_farther_than_5km=int((distance[gained] > 5).sum()),
        gained_metrics=metrics(result['error_m_s'][gained]),
        gained_control_idw_metrics=metrics(prediction-truth),
        counterfactual_weak_metrics=metrics(counter_error),
        counterfactual_strong_matched_metrics=metrics(result['error_m_s'][ids[matched]]),
        counterfactual_weak_successes=len(cx))
    # Matched source locations: exact detector coordinates, not nearest neighbours.
    lookup = {tuple(p): i for i,p in enumerate(control['xy']) if control['eligible'][i]}
    pairs = [(i, lookup[tuple(p)]) for i,p in enumerate(xy) if use[i] and tuple(p) in lookup]
    a,b = np.array(pairs, int).reshape(-1,2).T
    row['common_current_metrics'] = metrics(result['error_m_s'][a])
    row['common_control_metrics'] = metrics(control['error_m_s'][b])
    return row


def save_npz(path, arrays):
    with path.with_suffix('.tmp').open('wb') as h:
        np.savez_compressed(h, **arrays)
    path.with_suffix('.tmp').replace(path)


def run(output):
    output = Path(output); c = json.loads((output/'experiment.json').read_text())
    identity(output); cv2.setNumThreads(1)
    folder = output/'members'; folder.mkdir(exist_ok=True)
    all_rows = []
    for member in range(c['members']):
        path = folder/f'{member:03d}.npz'; record = folder/f'{member:03d}.json'
        if record.exists():
            saved = json.loads(record.read_text()); assert checksum(path) == saved['sha256']
            all_rows.extend(saved['rows']); continue
        data = generate(c, member)
        outcomes = {(t,d): evaluate(data,c,t,d) for t in c['thresholds_mm_h'] for d in c['contrasts_dbr']}
        rows = []
        for (t,d), result in outcomes.items():
            row = compare(result, outcomes[t,.1], outcomes[1.,.1], c, data, t)
            row.update(member=member, threshold_mm_h=t, contrast_dbr=d,
                       retained_fraction=float((data['before_mm_h'] > t).mean()),
                       generation_tolerance=bool(data['generation_tolerance']))
            rows.append(row)
            data.update({f't{t:g}_d{d:g}__{k}': v for k,v in result.items()})
        save_npz(path, data)
        atomic_json(record, serial(dict(sha256=checksum(path), rows=rows)))
        all_rows.extend(rows)
        print(f'member {member+1}/{c["members"]}: '+', '.join(f'T={r["threshold_mm_h"]:g} D={r["contrast_dbr"]:g} n={r["eligible"]} gained={r["gained_perimeter"]}' for r in rows), flush=True)
    atomic_json(output/'per_member.json', all_rows)
    summarize(output, all_rows, c)


def summarize(output, rows, c):
    summary = []
    for t in c['thresholds_mm_h']:
        for d in c['contrasts_dbr']:
            group = [r for r in rows if r['threshold_mm_h']==t and r['contrast_dbr']==d]
            controls = [r for r in rows if r['threshold_mm_h']==t and r['contrast_dbr']==.1]
            means = {k: float(np.mean([r[k] for r in group])) for k in ['detected','detected_perimeter','eligible','perimeter_eligible',
                'gained_perimeter','occupied_boxes','added_boxes_vs_control','lost_boxes_vs_control','gained_perimeter_new_boxes',
                'added_boxes_vs_original','control_tracks_lost','gained_farther_than_5km']}
            for k in ['rmse_m_s','median_m_s','p90_m_s']:
                means[k] = float(np.mean([r[k] for r in group if r[k] is not None]))
            def pooled(key):
                count = sum(r[key]['n'] for r in group)
                return dict(n=count, rmse_m_s=float(np.sqrt(sum(r[key]['n']*(r[key]['rmse_m_s'] or 0)**2 for r in group)/count)) if count else None)
            changes = np.array([r['rmse_m_s']-b['rmse_m_s'] for r,b in zip(group,controls)])
            rng = np.random.default_rng(20261201)
            boot = rng.choice(changes, (2000,len(changes)), replace=True).mean(axis=1)
            summary.append(dict(threshold_mm_h=t, contrast_dbr=d, members=len(group), means=means,
                paired_rmse_change_m_s=float(changes.mean()), paired_rmse_change_bootstrap95=np.quantile(boot,[.025,.975]).tolist(),
                gained=pooled('gained_metrics'), gained_control_idw=pooled('gained_control_idw_metrics'),
                counterfactual_weak=pooled('counterfactual_weak_metrics'), counterfactual_strong_matched=pooled('counterfactual_strong_matched_metrics'),
                common_current=pooled('common_current_metrics'), common_control=pooled('common_control_metrics')))
    atomic_json(output/'summary.json', dict(conditions=summary, independent_members=c['members'],
        weighting='Equal-member mean metrics; gained/common subset RMSE also pooled over tracks. Bootstrap resamples paired independent members.',
        generated_tolerance_passes=sum(r['generation_tolerance'] for r in rows[::9]),
        limits='One observed parameter environment. No rainfall evolution; no dense reconstruction or general optimum claim. Perimeter attribution is operational. 20-pixel endpoint buffer does not ensure complete multiscale pyramid support.'))
    columns = ['threshold_mm_h','contrast_dbr','members',*summary[0]['means'].keys(),'paired_rmse_change_m_s']
    with (output/'summary.csv').open('w') as h:
        writer = csv.DictWriter(h,fieldnames=columns); writer.writeheader()
        for r in summary:
            writer.writerow({k:r[k] for k in ['threshold_mm_h','contrast_dbr','members','paired_rmse_change_m_s']}|r['means'])
    atomic_json(output/'status.json', dict(complete=True, members=c['members'], conditions=len(summary), pairs=len(rows)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['select','run'])
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--members', type=int, default=16)
    args = parser.parse_args()
    if args.action == 'select': select(args.output, args.members)
    else: run(args.output)


if __name__ == '__main__':
    main()
