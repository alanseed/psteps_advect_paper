"""Frozen, file-only E2 inventory/pilot/main runner with per-condition checkpoints."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import fcntl
import json
from pathlib import Path
import resource
import shutil
import subprocess
import time

import cv2
import numpy as np
from scipy.ndimage import map_coordinates
from pysteps import extrapolation
from pysteps_param import gen_calibrated_stoch_field
from pysteps_param.steps_params import StepsParameters
from pysteps_param.advection.sparse import extract_sparse_vectors, prepare_lk_images
from pysteps_param.rain_stats_compute import power_spectrum_1D
from pysteps_param_bom_cases.event_lk import support_at

from .cases_io import atomic_json, digest
from .e2_sources import RUNS, ROOT, checksum, serial, software, select_sources
from .e2_numerics import WIDTHS, METHODS, power_law_motion, invert_map, predictions, sample, paired_budget, variogram_budget
from .provenance import ensure_writable
from .spatial_structure import EDGES

BASE = RUNS/'paper/lk_response'
DEFAULT_INVENTORY = BASE/'e2_inventory_v1'


@contextmanager
def exclusive(path):
    with Path(path).open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('An E2 runner already holds this archive lock') from exc
        yield


def seeds(stage, environment, block):
    namespace = {'pilot':0, 'development':1, 'transfer':2, 'e4_reserve':3}[stage]
    return [np.random.SeedSequence([2026112602, namespace, environment, block, stream]).generate_state(4).tolist()
            for stream in [0, 1]]


def prepare(output, inventory, stage, pilot=None):
    output, inventory = Path(output), Path(inventory)
    ensure_writable(output)
    if output.exists():
        raise ValueError('New execution requires a new output directory')
    source = json.loads((inventory/'inventory.json').read_text())
    amplitudes = source.get('motion_amplitude_factors', [.75, 1.5])
    if (not amplitudes or not np.isfinite(amplitudes).all() or min(amplitudes) <= 0
            or len({f'{a:.2f}' for a in amplitudes}) != len(amplitudes)):
        raise ValueError('Motion amplitude factors must be finite, positive and have distinct archive keys')
    if checksum(inventory/'source_documents.bson') != source['source_documents_sha256']:
        raise ValueError('Selected source snapshot changed')
    for name, expected in source.get('motion_revision', {}).get('evidence_sha256', {}).items():
        if checksum(inventory/name) != expected:
            raise ValueError(f'OK motion evidence changed: {name}')
    if stage == 'main':
        if pilot is None:
            raise ValueError('Main requires a completed development pilot')
        pilot = Path(pilot)
        review = json.loads((pilot/'pilot_report.json').read_text())
        truth_ok=(review.get('truth_reference_checks_passed',False)
                  if review.get('tracking_direction')=='backward'
                  else review.get('renderer_unique_map_check_passed',False))
        if not (review['numerical_checks_passed'] and review['complete']
                and review.get('accepted_for_main', False) and truth_ok):
            raise ValueError('Pilot numerical/map acceptance not complete; main is blocked')
        if not json.loads((pilot/'experiment.json').read_text()).get('rainfall_placement',{}).get('enabled',False):
            raise ValueError('Main requires a centred-rainfall pilot with the same placement rule')
        if review.get('tracking_direction')!='backward':
            raise ValueError('Backward E2 requires an accepted backward-tracking pilot')
        if json.loads((pilot/'experiment.json').read_text())['inventory_sha256'] != checksum(inventory/'inventory.json'):
            raise ValueError('Main inventory differs from development pilot')
    output.mkdir(parents=True)
    jobs = []
    for e in source['environments']:
        if stage == 'pilot' and e['split'] != 'development':
            continue
        for block in range(4 if stage == 'pilot' else 32):
            phase = 'pilot' if stage == 'pilot' else e['split']
            rain_seed, motion_seed = seeds(phase, e['environment'], block)
            jobs.append(dict(environment=e['environment'], split=e['split'], block=block,
                             phase=phase, rain_seed=rain_seed, motion_seed=motion_seed))
    settings = dict(schema=3, time_zone='UTC', stage=stage, inventory=str(inventory.resolve()),
        tracking_direction='backward',
        truth_reference='saved destination-to-source backward displacement, m/s, no sign reversal',
        inventory_sha256=checksum(inventory/'inventory.json'), sources=source,
        protocol_sha256=checksum(ROOT/'docs/e2_gaussian_response_protocol.md'),
        software=software(), jobs=jobs, betas=[2.3, 2.7, 3.1], amplitudes=amplitudes,
        interval_seconds=300., pixel_metres=1000., shape=[250,250], widths=WIDTHS,
        kernel_truncate_sigma=4., kernel_tail_l1_bound=.000127,
        truth_tolerance_pixels=None, truth_maximum_updates=None, inverse_solver_used=False,
        truth_boundary='Transported-image destination and mapped earlier source must be available; no inverse map',
        renderer=dict(n_iter=1, interp_order=1, map_coordinates_mode='constant', outval='NaN'),
        minimum_vectors=20, minimum_pairs=30, minimum_members_for_formal_curves=24,
        adequacy_margin=.05, bootstrap_draws=1000, calibrated_gain_bounds=[0.,2.],
        calibration_widths=WIDTHS, calibration_losses=['ordinary','huber_1_m_s'],
        calibrated_width_policy='Select among declared five exact Gaussian kernels; no interpolation of response fields',
        common_support='All compared fixed kernels complete and finite, unchanged accepted LK, finite endpoints; save all tracks and masks',
        normalization='component population variance over all finite full-grid interval truth; identical denominator for every term',
        interior_margin_pixels=10,
        boundary_rule=dict(minimum_km=10.,endpoints='both',metric='Euclidean to outermost image pixel centres and nearest NaN pixel centre',enforced=True),
        rainfall_placement=dict(enabled=True,rule='rounded integer wet-area centroid shift toward domain centre',
            placement_inflow='zero rainfall represented by -0.1 dBR',transport_inflow='NaN',wrap=False,
            choice='rainfall alone, before transport or LK; no seed replacement',
            provenance='retain raw generated field, shift, clipping, and before/after rainfall descriptors'),
        pilot_reference=None if stage == 'pilot' else dict(path=str(pilot.resolve()), report_sha256=checksum(pilot/'pilot_report.json')))
    if 'motion_revision' in source:
        settings['motion_protocol_sha256'] = checksum(ROOT/'docs/e2_ok_motion_revision.md')
        shutil.copyfile(ROOT/'docs/e2_ok_motion_revision.md', output/'frozen_motion_protocol.md')
    atomic_json(output/'experiment.json', serial(settings))
    shutil.copyfile(ROOT/'docs/e2_gaussian_response_protocol.md', output/'frozen_protocol.md')
    source_dir = output/'software'; source_dir.mkdir()
    for i, path in enumerate(settings['software']['sources']):
        shutil.copyfile(path, source_dir/f'{i:02d}_{Path(path).name}')
    for repo in [ROOT, Path('/home/alanseed/wrnz/pysteps_param'), Path('/home/alanseed/alan/pysteps_param_bom_cases')]:
        label = repo.name
        (source_dir/f'{label}.diff').write_bytes(subprocess.check_output(['git','-C',str(repo),'diff','HEAD']))
        (source_dir/f'{label}.status').write_bytes(subprocess.check_output(['git','-C',str(repo),'status','--short']))
    return settings


def validate(output):
    output = Path(output)
    c = json.loads((output/'experiment.json').read_text())
    if software() != c['software']:
        raise ValueError('Execution software changed; use a new experiment archive')
    if checksum(Path(c['inventory'])/'inventory.json') != c['inventory_sha256']:
        raise ValueError('Source inventory changed; incompatible resume')
    if checksum(output/'frozen_protocol.md') != c['protocol_sha256']:
        raise ValueError('Frozen protocol changed')
    if checksum(Path(c['inventory'])/'source_documents.bson') != c['sources']['source_documents_sha256']:
        raise ValueError('Frozen source documents changed')
    if 'motion_protocol_sha256' in c and checksum(output/'frozen_motion_protocol.md') != c['motion_protocol_sha256']:
        raise ValueError('Frozen OK motion protocol changed')
    for name, expected in c['sources'].get('motion_revision', {}).get('evidence_sha256', {}).items():
        if checksum(Path(c['inventory'])/name) != expected:
            raise ValueError(f'OK motion evidence changed: {name}')
    return c


def checkpoint(output, key):
    path = Path(output)/'pairs'/f'{key}.npz'
    record = path.with_suffix('.json')
    if not record.exists():
        if path.exists():
            raise ValueError(f'Unpublished payload requires explicit recovery: {path}')
        return None
    r = json.loads(record.read_text())
    if checksum(path) != r['payload_sha256']:
        raise ValueError('Immutable pair checksum mismatch')
    return r


def one_block(arguments):
    output, c, job = arguments
    output = Path(output); started = time.monotonic(); cv2.setNumThreads(1)
    e = next(e for e in c['sources']['environments'] if e['environment'] == job['environment'])
    existing = []
    for beta in c['betas']:
        for amp in c['amplitudes']:
            key = f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
            existing.append(checkpoint(output, key))
    if all(r is not None for r in existing):
        return existing
    params = StepsParameters(metadata={'experiment':'E2'}, **e['rain_parameters'])
    rain_start = time.monotonic()
    generated = gen_calibrated_stoch_field(params, 250, 250, 1., e['scale_break_km'], 0.,
                                           rng=np.random.default_rng(job['rain_seed']), zerovalue=-.1)
    raw_rain = generated.field
    before = np.where(raw_rain > 0, raw_rain, -.1)
    from .e2_placement import centre_rain, descriptors
    unplaced=before.copy()
    before,placement=centre_rain(unplaced)
    original_rainfall=descriptors(unplaced)
    wet = before[before > 0]
    _, spectrum = power_spectrum_1D(before, e['scale_break_km'])
    realized = dict(rain_fraction=float((before > 0).mean()), wet_mean_dbr=float(wet.mean()),
        wet_sd_dbr=float(wet.std()), beta_1=spectrum['beta_1'], beta_2=spectrum['beta_2'],
        spectral_calibration_distance=generated.distance, calibration_attempts=generated.attempts,
        calibration_tolerance_achieved=generated.tolerance_achieved,
        rain_generation_seconds=time.monotonic()-rain_start)
    yy, xx = np.indices((250,250)); grid = np.column_stack([xx.ravel(), yy.ravel()]).astype(float)
    rows = []
    for beta in c['betas']:
        for amp in c['amplitudes']:
            trial_started = time.monotonic()
            key = f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
            previous = checkpoint(output, key)
            if previous is not None:
                rows.append(previous); continue
            motion = power_law_motion(beta, c['sources']['mean_velocity_m_s'],
                      np.array(c['sources']['sd_reference_m_s'])*amp, job['motion_seed'])
            transport_start = time.monotonic()
            images, backward = extrapolation.get_method('semilagrangian')(before, motion*.3, 1,
                outval=np.nan, return_displacement=True, n_iter=1, interp_order=1, map_coordinates_mode='constant')
            after = images[0]
            if c.get('tracking_direction')=='backward':
                from .e2_backward import measure, publish
                transport_seconds=time.monotonic()-transport_start
                arrays,record=measure(before,after,backward,c['sources']['lk_parameters'],
                                      c['pixel_metres'],c['interval_seconds'])
                arrays.update(before_dbr=before,after_dbr=after,backward_displacement=backward,
                              raw_generator_dbr=raw_rain,prescribed_velocity=motion)
                record.update(key=key,job=job,beta=beta,amplitude=amp,rainfall=realized,
                              placement=placement,original_rainfall=original_rainfall,
                              elapsed_seconds=time.monotonic()-trial_started,
                              worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                record['timings']['transport']=transport_seconds
                rows.append(publish(output,key,arrays,record))
                continue
            displacement, inversion = invert_map(backward, grid)
            truth = displacement.T.reshape(2,250,250)/.3
            transport_seconds = time.monotonic()-transport_start
            track_start = time.monotonic()
            sparse = extract_sparse_vectors(np.stack([before, after]), parameters=c['sources']['lk_parameters'])
            tracking_seconds = time.monotonic()-track_start
            xy = sparse.xy.astype(float); y = sparse.uv.astype(float)/.3
            endpoint = support_at(np.isfinite(before), xy) & support_at(np.isfinite(after), xy+sparse.uv)
            base_patch = support_at(np.isfinite(before), xy, 15) & support_at(np.isfinite(after), xy+sparse.uv, 15)
            prepared = prepare_lk_images(np.stack([before, after]), parameters=c['sources']['lk_parameters'])
            # Native preparation retains missing-mask provenance even though OpenCV
            # fills masked values internally. Filled pixels never certify support.
            mask_preserved = bool(np.all(np.ma.getmaskarray(prepared[1])[~np.isfinite(after)]))
            if not mask_preserved:
                raise ValueError('Native image preparation lost the missing inflow mask')
            filter_start = time.monotonic(); pred = predictions(truth, xy)
            eligible = ~sparse.outlier_mask & endpoint & np.isfinite(pred).all(axis=(0,2))
            h8_eligible = ~sparse.outlier_mask & endpoint & np.isfinite(pred[[0,3]]).all(axis=(0,2))
            dense_values = truth[:, inversion['converged'].reshape(250,250)]
            mean, variance = dense_values.mean(axis=1), dense_values.var(axis=1)
            direct, direct_info = invert_map(backward, xy)
            direct /= .3
            sampled = pred[0]
            difference = abs(direct-sampled)
            record = dict(key=key, job=job, beta=beta, amplitude=amp,
                status='scorable' if eligible.sum() >= 20 else 'insufficient_common_support',
                counts={**sparse.counts, 'common_eligible':int(eligible.sum()), 'gaussian8_eligible':int(h8_eligible.sum()),
                        'endpoint_valid':int(endpoint.sum()), 'base_patch_valid':int(base_patch.sum())},
                mean_truth_m_s=mean, variance_truth_m2_s2=variance,
                sampled_truth_variance_m2_s2=np.var(sampled[eligible], axis=0) if eligible.any() else None,
                truth_valid_pixels=int(inversion['converged'].sum()), out_of_map_points=int(inversion['outside'].sum()),
                numerical_failures=int(inversion['failed'].sum()),
                maximum_residual_pixels=float(inversion['residual'][inversion['converged']].max(initial=0)),
                extended_solver_points=int((inversion['iterations'] > 100).sum()),
                maximum_solver_updates=int(inversion['iterations'].max(initial=0)),
                sampled_vs_direct_truth_max_m_s=float(np.max(difference[np.isfinite(difference)],initial=0)),
                finite_image_fractions=[1., float(np.isfinite(after).mean())],
                displacement_quantiles_pixels=np.quantile(np.linalg.norm(displacement[inversion['converged']], axis=1), [.5,.9,.95,.99,1.]),
                rainfall=realized, missing_mask_preserved=mask_preserved,
                timings=dict(transport=transport_seconds, tracking=tracking_seconds, filtering=time.monotonic()-filter_start))
            if eligible.sum() >= 20:
                t = pred[0,eligible]; p = pred[3,eligible]; obs = y[eligible]
                record['gaussian8_budget'] = paired_budget(t,p,obs)
                curves, count = variogram_budget(xy[eligible],t,p,obs)
            else:
                curves, count = {}, np.zeros(len(EDGES)-1, int)
            arrays = dict(before_dbr=before, raw_generator_dbr=raw_rain, after_dbr=after,
                finite_before=np.isfinite(before), finite_after=np.isfinite(after), backward_displacement=backward,
                prescribed_velocity=motion, interval_velocity=truth, truth_valid=np.isfinite(truth).all(axis=0),
                inverse_residual_pixels=inversion['residual'].reshape(250,250),
                inverse_iterations=inversion['iterations'].reshape(250,250),
                inverse_outside=inversion['outside'].reshape(250,250), inverse_failed=inversion['failed'].reshape(250,250),
                xy=xy, velocity_m_s=y, tracked_uv_pixels=sparse.uv, detected_xy=sparse.detected_xy,
                outlier_mask=sparse.outlier_mask, endpoint_valid=endpoint, base_patch_valid=base_patch,
                eligible=eligible, gaussian8_eligible=h8_eligible, predictions=pred, direct_sparse_truth=direct,
                direct_sparse_residual_pixels=direct_info['residual'], pair_counts=count,
                **{'gamma_'+k:v for k,v in curves.items()})
            path = output/'pairs'/f'{key}.npz'; path.parent.mkdir(exist_ok=True)
            temporary = path.with_suffix('.tmp')
            with temporary.open('wb') as handle:
                np.savez_compressed(handle, **arrays)
            temporary.replace(path)
            record['payload_sha256'] = checksum(path)
            record['elapsed_seconds'] = time.monotonic()-trial_started
            record['worker_peak_rss_kib'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            atomic_json(path.with_suffix('.json'), serial(record)); rows.append(serial(record))
    return rows


def run(output, workers=4, split=None, limit_blocks=None):
    output = Path(output); ensure_writable(output)
    with exclusive(output/'.lock'):
        c = validate(output)
        jobs = [j for j in c['jobs'] if split is None or j['split'] == split]
        if c['stage'] == 'main' and any(j['split'] == 'transfer' for j in jobs):
            freeze = output/'analysis'/'development_model.json'
            if not freeze.exists():
                raise ValueError('Freeze the development model before generating transfer pairs')
            model=json.loads(freeze.read_text())
            if model['experiment_sha256']!=checksum(output/'experiment.json') or model['analysis_source_sha256']!=checksum(ROOT/'src/psteps_advect/e2_analysis.py'):
                raise ValueError('Frozen development model identity differs from execution')
            for row in model['development_pairs']:
                if checkpoint(output,row['key'])['payload_sha256']!=row['sha256']:
                    raise ValueError('Development bank changed after calibration freeze')
        if limit_blocks is not None:
            jobs = jobs[:limit_blocks]
        started = time.monotonic(); records = []
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(one_block, (str(output), c, j)): j for j in jobs}
            for i, f in enumerate(as_completed(futures), 1):
                records.extend(f.result())
                print(f'E2 {c["stage"]}: {i}/{len(jobs)} blocks; {len(records)} pair records', flush=True)
        atomic_json(output/f'execution_{split or "all"}.json', dict(phase=c['stage'], split=split,
                    completed_blocks=len(jobs), pairs=len(records), workers=workers, elapsed_seconds=time.monotonic()-started))
    return records


def pilot_report(output, controls):
    output = Path(output); c = validate(output)
    if c.get('tracking_direction')=='backward':
        from .e2_backward import report
        return report(output)
    rows = [json.loads(p.read_text()) for p in sorted((output/'pairs').glob('*.json'))]
    expected = len(c['jobs'])*6
    if len(rows) != expected:
        raise ValueError('Incomplete pilot ledger')
    maximum = max(r['displacement_quantiles_pixels'][-1] for r in rows)
    report = dict(complete=True, pairs=len(rows), independent_blocks=len(c['jobs']),
        numerical_checks_passed=bool(controls['passed'] and all(r['numerical_failures'] == 0 and r['missing_mask_preserved'] for r in rows)),
        controls=controls, common_eligible_quantiles=np.quantile([r['counts']['common_eligible'] for r in rows], [0,.25,.5,.75,1.]),
        h8_eligible_quantiles=np.quantile([r['counts']['gaussian8_eligible'] for r in rows], [0,.25,.5,.75,1.]),
        scorable_pairs=sum(r['status'] == 'scorable' for r in rows),
        maximum_displacement_pixels=maximum, interior_margin_pixels=int(np.ceil(maximum))+15*2**3,
        interior_interpretation='Conservative full-pyramid/window footprint. May leave no supported interior on a 250-pixel domain; never lower margin to obtain a pass.',
        maximum_inverse_residual_pixels=max(r['maximum_residual_pixels'] for r in rows),
        maximum_sparse_vs_grid_truth_difference_m_s=max(r['sampled_vs_direct_truth_max_m_s'] for r in rows),
        mean_seconds_per_pair=float(np.mean([r['elapsed_seconds'] for r in rows])),
        estimated_1152_pair_worker_seconds=1152*np.mean([r['elapsed_seconds'] for r in rows]),
        total_bytes=sum(p.stat().st_size for p in (output/'pairs').glob('*')),
        peak_worker_rss_kib=max(r['worker_peak_rss_kib'] for r in rows),
        rainfall=[dict(environment=e['environment'], target=e['observed'],
                      realized=[r['rainfall'] for r in rows if r['job']['environment'] == e['environment'] and r['beta']==2.3 and r['amplitude']==.75])
                  for e in c['sources']['environments'] if e['split']=='development'],
        decisions=dict(beta=[2.3,2.7,3.1], blocks_per_environment=32, kernel_truncate_sigma=4., adequacy_margin=.05,
            support='Retain all planned blocks and unavailable outcomes; no seed replacement or support-tuned redesign.',
            rainfall='Observed parameters are targets. Native direct-domain generator cannot guarantee exact realized WAR/wet moments/spectra; report discrepancies.',
            freeze='Main may start only after numerical controls, resume and incompatible-input checks pass.'))
    atomic_json(output/'pilot_report.json', serial(report))
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('command', choices=['inventory','prepare','run','pilot-report'])
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--inventory', type=Path, default=DEFAULT_INVENTORY)
    p.add_argument('--stage', choices=['pilot','main'], default='pilot')
    p.add_argument('--pilot', type=Path)
    p.add_argument('--split', choices=['development','transfer'])
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--limit-blocks', type=int)
    args = p.parse_args()
    if args.command == 'inventory':
        select_sources(args.output)
    elif args.command == 'prepare':
        prepare(args.output, args.inventory, args.stage, args.pilot)
    elif args.command == 'run':
        run(args.output, args.workers, args.split, args.limit_blocks)
    else:
        from .e2_verification import controls
        pilot_report(args.output, controls())


if __name__ == '__main__':
    main()
