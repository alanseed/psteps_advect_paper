"""Replay the 96 prespecified Sydney development sequences and build full-track predictors."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import cv2
import numpy as np
from pysteps_param.advection import classified as akl

from check_lk_selection_stages import ARCHIVE, analyse, digest, read, replay, sample

ROOT = ARCHIVE.parents[1] / 'lk_selection_stage3_v1'
NAMES = (*akl.CANDIDATE_FEATURES, 'temporal_departure_km')


def case_name(env, block):
    rate = ('slow', 'median', 'fast')[block % 3]
    amplitude = ('0.75', '1.50')[block // 3 % 2]
    return f'e{env}_m{block:03}_b2.7_a{amplitude}_{rate}'


def predictors(rain, xy, uv, settings):
    images = np.stack([akl.dB_transform(r, threshold=1., zerovalue=-.1)[0] for r in rain])
    endpoints = xy + uv
    global_result = akl.estimate_global_translation(*images, maximum_displacement_pixels=20,
                        coarse_factor=4, minimum_pixels=1000, maximum_iterations=80)
    def quality(displacement):
        return akl.advected_patch_quality(*images, endpoints, displacement,
                                          rainfall_images=rain, rain_threshold=1.)['correlation']
    patch = quality(uv)
    closure = np.full(len(xy), np.nan)
    prepared = akl.prepare_lk_images(images, parameters=settings)
    if prepared and len(xy):
        reverse, ok, _ = akl.reverse_track(*prepared, endpoints, lk_kwargs=settings['lk_kwargs'])
        closure[ok] = np.linalg.norm(reverse[ok]-xy[ok], axis=1)
    departure = np.full(len(xy), np.nan)
    advantage = np.full(len(xy), np.nan)
    if global_result.success:
        g = global_result.displacement_xy_pixels
        departure = np.linalg.norm(uv*(1000/300)-g*(1000/300), axis=1)
        advantage = quality(np.broadcast_to(g, uv.shape))-patch
    texture = akl._local_texture(images[0], 31)
    boundary = akl._rain_boundary_distance(rain[1], 1., 1.)
    return np.column_stack([departure, patch, advantage, closure, akl._sample(rain[0], xy),
            akl._sample(texture, xy), akl._sample(boundary, endpoints), akl._neighbour_count(xy, 1., 25.)])


def check_auckland(rain, xy, matrix):
    axis = np.arange(rain.shape[-1])*1000.
    d = akl.ClassifiedAdvection.lk_classify_v1().diagnostics(*rain, timestep_seconds=300,
                                                           x_metres=axis, y_metres=axis)
    lookup = {tuple(p):i for i,p in enumerate(xy)}
    subset = [lookup[tuple(p)] for p in d.lk_vectors.xy_pixels]
    assert len(subset) == len(set(subset))
    for j,name in enumerate(akl.CANDIDATE_FEATURES):
        values = matrix[subset,j] if j != 7 else akl._neighbour_count(xy[subset], 1., 25.)
        np.testing.assert_allclose(values, d.classification.features[name], atol=2e-5, rtol=1e-5)
    return len(subset)


@lru_cache(maxsize=1)
def banked_checkpoints():
    report = Path(__file__).resolve().parents[1] / 'docs/lk_selection_stage3.json'
    if not report.exists():
        return {}
    bank = read(report)
    if digest(ARCHIVE/'experiment.json') != bank['archive_manifest_sha256']:
        raise ValueError('Sydney archive differs from the banked development run')
    return {row['case']:row['feature_sha256'] for row in bank['inventory']}


def build(key):
    cv2.setNumThreads(1)
    env, block = key
    case = case_name(env, block)
    output = ROOT / (case+'.npz')
    if output.exists():
        expected = banked_checkpoints().get(case)
        if expected is not None and digest(output) != expected:
            raise ValueError(f'Feature checkpoint differs from banked run: {case}')
        return case
    config = read(ARCHIVE/'experiment.json')
    frames, backward, source_hash = replay(ARCHIVE, config, case)
    rain = np.stack([frames[t]['rain_mm_h'] for t in (2,1)])
    settings = config['lk_parameters']
    prior, now = [akl.extract_sparse_vectors(np.stack([frames[t]['dbr'], frames[t-1]['dbr']]),
                                             parameters=settings) for t in (1,2)]
    xy, uv = now.xy, now.uv
    truth = sample(backward, xy)
    valid_truth = sample(frames[2]['available'][None].astype(float), xy)[:,0] >= 1.-1e-10
    features = predictors(rain, xy, uv, settings)
    previous = analyse(prior.xy, prior.uv, rain[0].shape) if len(prior.xy) else None
    temporal = np.linalg.norm(uv-sample(previous, xy), axis=1) if previous is not None else np.full(len(xy),np.nan)
    overlap = check_auckland(rain, xy, features) if block == 0 else -1
    temp = output.with_suffix('.tmp.npz')
    np.savez_compressed(temp, xy=xy, uv=uv, truth=truth, valid_truth=valid_truth, outlier=now.outlier_mask,
                        x=np.column_stack([features, temporal]), rain=rain[0], target=frames[3]['rain_mm_h'],
                        previous_count=len(prior.xy), source_hash=source_hash, overlap=overlap)
    temp.replace(output)
    return case


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=6)
    a = p.parse_args()
    ROOT.mkdir(exist_ok=True)
    keys = [(env, block) for block in range(32) for env in (0,2,4)]
    with ProcessPoolExecutor(a.workers) as pool:
        for case in pool.map(build, keys):
            print(case, flush=True)
