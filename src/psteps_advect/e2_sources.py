"""Read-only E2 source selection and scientific execution identity."""
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import inspect
import json
from pathlib import Path
import subprocess

import bson
import numpy as np

from .cases_io import atomic_json, digest, ResearchStore
from .provenance import ROOT

RUNS = Path.home()/'data/alan/psteps_advect_data/runs'
E1 = RUNS/'paper/event_characterisation/syd_2025_characterisation_v1'


def checksum(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def serial(value):
    if isinstance(value, dict):
        return {str(k): serial(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [serial(v) for v in value]
    if isinstance(value, datetime):
        return value.replace(tzinfo=timezone.utc).isoformat().replace('+00:00', 'Z')
    if isinstance(value, np.generic):
        return serial(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, bson.ObjectId):
        return str(value)
    return value


def software():
    import cv2
    import pysteps_param.stochastic_generator as rain
    import pysteps_param.rain_stats_compute as stats
    import pysteps_param.advection._sparse_lk as lk
    import pysteps.extrapolation.semilagrangian as transport
    paths = [ROOT/'src/psteps_advect'/f'e2_{name}.py'
             for name in ['sources', 'numerics', 'experiment', 'verification', 'backward', 'acceptance', 'placement', 'analysis']]
    paths += [ROOT/'src/psteps_advect/cases_io.py', ROOT/'src/psteps_advect/spatial_structure.py',
              ROOT/'src/psteps_advect/response_filters.py']
    paths += [Path(inspect.getfile(m)) for m in [rain, stats, lk, transport, lk.track_features,
               lk.morph_opening, lk.detect_outliers, lk.feature.get_method('shitomasi')]]
    paths += [Path(cv2.__file__).parent/'cv2.abi3.so']
    paths = sorted(set(p for p in paths if p.exists()))
    return dict(sources={str(p): checksum(p) for p in paths},
                packages={k: version(k) for k in ['numpy', 'scipy', 'pysteps', 'pysteps-param', 'opencv-python']})


def select_sources(output):
    """Resolve the agreed six environments without opening synthetic test outcomes."""
    from pysteps_param import get_db
    from pysteps_param_bom_cases.event_lk import research_lk_parameters
    output = Path(output)
    if output.exists():
        raise ValueError('Source inventory requires a new directory')
    output.mkdir(parents=True)
    db = get_db(target_db='BOM_advection')
    records = [json.loads(line) for line in (E1/'per_time.jsonl').read_text().splitlines()]
    events = [json.loads(line) for line in (E1/'per_event.jsonl').read_text().splitlines()]
    panel = json.loads((E1/'environment_selection.json').read_text())['candidate_environments']
    runs = []
    for collection, key in [('runs', 'syd_2025_fixed_lk_v1'), ('field_parameter_runs', 'syd_2025_fields_v1'),
                            ('characterisation_runs', 'syd_2025_characterisation_v1')]:
        r = db[collection].find_one({'_id': key})
        if r is None or r['status'] != 'complete' or digest(r['manifest']) != r['manifest_sha256']:
            raise ValueError(f'Unverified source run {key}')
        runs.append(r)
    lk_settings = research_lk_parameters()
    if digest(lk_settings) != digest(runs[0]['manifest']['lk_parameters']):
        raise ValueError('Current LK differs from the completed E1 extraction')
    native = db.client['BOM'].archive_runs.find_one({'_id': 'syd_2025_archive_v2'})
    if native is None or native['status'] != 'complete':
        raise ValueError('Native archive acceptance is unavailable')
    descriptors = ['rain_fraction', 'ordinary_stdev_db', 'beta_1', 'beta_2']
    fields, selections, candidates, raw = [], [], [], []
    by_event = {e['storm_id']: e for e in events}
    for index, source in enumerate(panel):
        storm = source['storm_id']
        times = [r for r in records if r['storm_id'] == storm]
        targets = np.array([by_event[storm]['statistics']['rain_'+k]['median'] for k in descriptors])
        scales = np.array([by_event[storm]['statistics']['rain_'+k]['iqr'] for k in descriptors])
        eligible = []
        for r in times:
            rainfall = r['rainfall']
            required = [rainfall.get(k) for k in descriptors+['latent_mean_db', 'latent_stdev_db']]
            compatible = (all(v is not None and np.isfinite(v) for v in required)
                          and .01 <= rainfall['rain_fraction'] < 1 and rainfall['latent_stdev_db'] > 0
                          and rainfall['beta_2'] <= rainfall['beta_1'] < 0)
            score = None
            if compatible:
                values = np.array([rainfall[k] for k in descriptors])
                score = float(np.mean(abs(values[scales > 0]-targets[scales > 0])/scales[scales > 0]))
                eligible.append((score, r['valid_time'], r))
            candidates.append(dict(environment=index, valid_time_utc=r['valid_time'].replace(' ', 'T')+'Z',
                                   compatible=compatible, distance=score, rainfall=rainfall))
        if not eligible:
            raise ValueError(f'No compatible source in agreed storm {storm}')
        score, _, selected = min(eligible, key=lambda r: (r[0], r[1]))
        f = db.field_parameters.find_one({'_id': bson.ObjectId(selected['rainfall_parameter_id'])})
        pair = ResearchStore(db).read({'_id': bson.ObjectId(selected['source_pair_id'])})
        if (digest(f) != selected['rainfall_parameter_sha256'] or
                digest(pair) != selected['source_pair_sha256']):
            raise ValueError('Selected source document changed since E1')
        live = db.advection_characterisation.find_one({'_id': selected['_id']})
        if live['document_sha256'] != selected['document_sha256']:
            raise ValueError('Selected E1 record changed')
        for collection, d in [('field_parameters', f), ('pairs', pair), ('advection_characterisation', live)]:
            raw.append(dict(collection=collection, document=d))
        params = dict(mean_db=f['latent_mean_db'], stdev_db=f['latent_stdev_db'],
                      rain_fraction=f['rain_fraction'], beta_1=f['beta_1'], beta_2=f['beta_2'])
        selections.append(dict(environment=index, storm_id=storm, war_tercile=source['war_tercile'],
            split='development' if source['split'] == 'development' else 'transfer',
            storm_start_utc=by_event[storm]['start'].replace(' ', 'T')+'Z',
            source_time_utc=selected['valid_time'].replace(' ', 'T')+'Z',
            field_parameter_sha256=digest(f), source_pair_sha256=digest(pair),
            source_payload_sha256=pair['payload_sha256'], distance=score,
            selection_descriptors=descriptors, target_medians=targets.tolist(), iqrs=scales.tolist(),
            rain_parameters=params, observed=selected['rainfall'], scale_break_km=f['scale_break_km'],
            transform=f['transform'], latent_fit_cutoff_dbr=f['nonzero_fit']['lower_limit_dbr']))
    sd = [float(np.median([e['statistics']['lk_sd_'+c]['median'] for e in events])) for c in ['u', 'v']]
    development = [e for e in events if e['split'] == 'development']
    centre = np.median([[e['statistics']['global_'+c]['median'] for c in ['u', 'v']] for e in development], axis=0)
    values = np.array([[e['statistics']['global_'+c]['median'] for c in ['u', 'v']] for e in development])
    scale = np.subtract(*np.quantile(values, [.75, .25], axis=0))
    ids = {e['storm_id'] for e in development}
    credible = [r for r in records if r['storm_id'] in ids and r['global_motion']['credible']]
    reference = min(credible, key=lambda r: (np.mean(abs(np.array([r['global_motion'][c] for c in ['u', 'v']])-centre)/scale), r['valid_time']))
    manifest = dict(schema=1, events=107, source_runs=[dict(run_id=r['_id'], manifest_sha256=r['manifest_sha256']) for r in runs],
        native_archive_manifest_sha256=native['manifest_sha256'], environments=selections,
        sd_reference_m_s=sd, mean_velocity_m_s=[reference['global_motion'][c] for c in ['u', 'v']],
        mean_source=dict(storm_id=reference['storm_id'], valid_time_utc=reference['valid_time'].replace(' ', 'T')+'Z', document_sha256=reference['document_sha256']),
        lk_parameters=lk_settings, source_files={str(E1/f): checksum(E1/f) for f in ['experiment.json', 'per_time.jsonl', 'per_event.jsonl', 'environment_selection.json', 'verification.json']},
        rain_mapping='Unclipped observed latent Normal location/scale -> StepsParameters mean_db/stdev_db; observed WAR and signed spectra; no temporal parameters. Core inverse_calibrated_v2 on 250x250, threshold output at 0 dBR to -0.1 dry. Realized wet moments/WAR/spectra must be reported, not assumed exact.')
    atomic_json(output/'candidates.json', serial(candidates))
    with (output/'source_documents.bson').open('wb') as handle:
        for d in raw+runs:
            handle.write(bson.BSON.encode(d))
    manifest['source_documents_sha256'] = checksum(output/'source_documents.bson')
    atomic_json(output/'inventory.json', serial(manifest))
    return manifest
