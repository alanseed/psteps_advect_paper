"""10 February: retrospective oracle-background +60 minute benchmark, with checkpoints."""
import argparse
from datetime import datetime,timezone
from hashlib import sha256
from io import BytesIO
import inspect
import fcntl
import json
from pathlib import Path
import shutil
import time
import bson
from bson import json_util
import gridfs
import numpy as np
from pysteps_param import get_db
from pysteps_param_bom_cases.event_lk import FieldCache,atomic_json
from pysteps_param_bom_cases.research_store import digest
from psteps_advect import oracle_background as rt
from psteps_advect import residual_transport as numerical
from psteps_advect import hierarchical_tracking as ht
from run_hierarchical_february import ARCHIVE as SOURCE,STORM

ROOT=Path(__file__).resolve().parents[1]
CONFIG_PATH=ROOT/'configs/experiments/e4_oracle_background_february10_v1.json'
CONFIG=json.loads(CONFIG_PATH.read_text())
RUN=CONFIG['run_id'];ARCHIVE=SOURCE.parent/RUN
MODELS=CONFIG['models']


def checksum(p):return sha256(Path(p).read_bytes()).hexdigest()


def inputs():
    m=json.loads((SOURCE/'manifest.json').read_text())
    v=json.loads((SOURCE/'verification.json').read_text());assert v['status']=='passed'
    slots=bson.BSON((SOURCE/'inputs.bson').read_bytes()).decode()['slots']
    rows=[json_util.loads(p.read_text()) for p in sorted((SOURCE/'pairs').glob('*.json'))]
    assert len(rows)==len(slots)==209
    return m,slots,rows


def freeze(m,rows):
    code=[Path(__file__),Path(inspect.getfile(rt)),Path(inspect.getfile(numerical)),Path(inspect.getfile(ht)),
          Path(inspect.getfile(FieldCache)),CONFIG_PATH,ROOT/'tests/test_oracle_background.py']
    manifest=dict(run_id=RUN,config=CONFIG,created_utc=datetime.now(timezone.utc).isoformat(),
        source_run=CONFIG['source_run'],source_configuration_sha256=m['configuration_sha256'],
        source_manifest_sha256=checksum(SOURCE/'manifest.json'),
        source_verification_sha256=checksum(SOURCE/'verification.json'),
        source_inputs_sha256=checksum(SOURCE/'inputs.bson'),
        source_code_sha256={str(p):checksum(p) for p in code},
        source_pair_checkpoint_sha256={str(r['index']):checksum(SOURCE/'pairs'/f'{r["index"]:04d}.json') for r in rows},
        planned_issues=197,expected_available_issues=183,shape=[250,250],
        development_event=False,independent_cases=False,retrospective_oracle_benchmark=True,
        source_control_manifest_sha256=checksum(SOURCE.parent/CONFIG['control_reference_run']/'manifest.json'))
    manifest['configuration_sha256']=digest({k:v for k,v in manifest.items() if k!='created_utc'})
    path=ARCHIVE/'manifest.json'
    if path.exists():
        old=json.loads(path.read_text())
        assert old['configuration_sha256']==manifest['configuration_sha256'],'Frozen experiment changed'
        return old
    ARCHIVE.mkdir(parents=True,exist_ok=True);(ARCHIVE/'cases').mkdir();(ARCHIVE/'source').mkdir()
    for i,p in enumerate(code):shutil.copy2(p,ARCHIVE/'source'/f'{i:02d}_{p.name}')
    shutil.copy2('docs/motion_evolution_experiment.md',ARCHIVE/'protocol_at_start.md')
    shutil.copy2(SOURCE/'inputs.bson',ARCHIVE/'source_inputs.bson')
    atomic_json(path,manifest)
    return manifest


def initial(i,rows):
    record=rows[i]
    if record['status']!='data':return None
    p=SOURCE/'pairs'/f'{i:04d}_dense.npz'
    assert checksum(p)==record['payloads']['dense']['sha256']
    with np.load(p) as a:w=a['hier_residual_forward_equivalent_m_s'].astype(float)
    selected=rows[i:i+13]
    if len(selected)!=13 or not all(r['global_motion']['credible'] for r in selected):return None
    g=np.array([[r['global_motion']['u'],r['global_motion']['v']] for r in selected])
    if not np.isfinite(g).all():return None
    return w,g


def score(predictions,observed):
    common=np.isfinite(observed)&np.isfinite(predictions).all(axis=0)
    scores={name:rt.spatial_correlation(z,observed,common) for name,z in zip(MODELS,predictions)}
    return scores,common


def convergence(m,slots,rows,load):
    path=ARCHIVE/'convergence.json'
    if path.exists():
        report=json.loads(path.read_text());assert report['status']=='passed';return report
    cases=[]
    for i in CONFIG['convergence_indices']:
        w,g=initial(i,rows);rain,_=load(slots[i]['current'])
        started=time.monotonic()
        a=rt.forecast(rain,w,g,step_seconds=CONFIG['integration_step_seconds'])
        b=rt.forecast(rain,w,g,step_seconds=CONFIG['convergence_step_seconds'])
        observed,_=load(slots[i+12]['current'])
        common=np.isfinite(observed)&np.isfinite(a['forecasts']).all(0)&np.isfinite(b['forecasts']).all(0)
        changes={};distance={}
        for k,name in enumerate(MODELS):
            ca=rt.spatial_correlation(a['forecasts'][k],observed,common)['correlation']
            cb=rt.spatial_correlation(b['forecasts'][k],observed,common)['correlation']
            changes[name]=abs(ca-cb)
            z=np.linalg.norm(a['departure_coordinates'][k]-b['departure_coordinates'][k],axis=0)
            distance[name]=float(np.quantile(z[common],.99))
        passed=(max(changes.values())<CONFIG['convergence_correlation_tolerance'] and
                max(distance.values())<CONFIG['convergence_departure_p99_tolerance_pixels'])
        cases.append(dict(index=i,common_pixels=int(common.sum()),absolute_correlation_changes=changes,
            departure_p99_difference_pixels=distance,passed=passed))
        print(f'Convergence {i}: max corr change {max(changes.values()):.6g}; p99 map {max(distance.values()):.6g} px; {time.monotonic()-started:.2f}s',flush=True)
    report=dict(status='passed' if all(c['passed'] for c in cases) else 'failed',cases=cases,
        created_utc=datetime.now(timezone.utc).isoformat(),purpose='Numerical timestep convergence, not model selection by skill')
    atomic_json(path,report)
    if report['status']!='passed':raise ValueError('Convergence failed; main experiment not started')
    return report


def run(pilot=False):
    ARCHIVE.mkdir(parents=True,exist_ok=True)
    with (ARCHIVE/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        m,slots,rows=inputs();manifest=freeze(m,rows)
        source=get_db(target_db='BOM');load=FieldCache(source,m['product'])
        convergence(m,slots,rows,load)
        if pilot:
            print('Pilot gates passed; no main cases published',flush=True);return
        db=source.client.BOM_motion_evolution
        db.nowcasts.create_index([('run_id',1),('issue_time',1),('lead_seconds',1)],unique=True)
        existing=db.runs.find_one({'_id':RUN})
        if existing:assert existing['configuration_sha256']==manifest['configuration_sha256']
        db.runs.update_one({'_id':RUN},{'$setOnInsert':dict(manifest=manifest,configuration_sha256=manifest['configuration_sha256'],
            created_utc=datetime.now(timezone.utc)),'$set':dict(status='running')},upsert=True)
        fs=gridfs.GridFS(db,collection='nowcast_fields')
        for i in range(197):
            key=dict(run_id=RUN,issue_time=rows[i]['valid_time'],lead_seconds=3600)
            checkpoint=ARCHIVE/'cases'/f'{i:04d}.json';local=ARCHIVE/'cases'/f'{i:04d}.npz'
            record=db.nowcasts.find_one(key)
            if record:
                assert record['configuration_sha256']==manifest['configuration_sha256']
                if record.get('payload_id'):
                    raw=local.read_bytes() if local.exists() else fs.get(record['payload_id']).read()
                    assert sha256(raw).hexdigest()==record['payload_sha256']
                    if not local.exists():local.write_bytes(raw)
                if not checkpoint.exists():checkpoint.write_text(json_util.dumps(record,indent=2))
                continue
            started=time.monotonic();issue=rows[i];target=rows[i+12]
            assert (target['valid_time']-issue['valid_time']).total_seconds()==3600
            record=dict(**key,index=i,target_index=i+12,target_time=target['valid_time'],storm_id=STORM,
                configuration_sha256=manifest['configuration_sha256'],source_pair_id=issue['_id'],
                initial_rain=slots[i]['current'],target_rain=slots[i+12]['current'],
                status='unavailable',reason=None,scores={},created_utc=datetime.now(timezone.utc))
            state=initial(i,rows)
            if state is None:record['reason']='initial_motion_or_future_background_unavailable'
            else:
                w,g=state
                rain,_=load(slots[i]['current'])
                # Oracle arms intentionally use the full-domain future analysed background sequence.
                # No background is re-estimated from forecast footprints or masks.
                fields=rt.forecast(rain,w,g,step_seconds=CONFIG['integration_step_seconds'])
                predictions=fields['forecasts'].astype(np.float32)
                observed,_=load(slots[i+12]['current'])
                scores,common=score(predictions,observed)
                coords=fields['departure_coordinates'].astype(np.float32)
                record.update(status='scored' if all(v['correlation'] is not None for v in scores.values()) else 'undefined_score',
                    scores=scores,background_m_s=g[0].tolist(),analysed_background_sequence_m_s=g[1:].tolist(),
                    analysed_background_valid_times=[rows[j]['valid_time'] for j in range(i+1,i+13)],
                    analysed_background_source_pair_ids=[rows[j]['_id'] for j in range(i+1,i+13)],
                    future_information_models=['oracle_background','oracle_total'],
                    background_endpoint_shift_difference_km=float(np.linalg.norm(g[1:].sum(0)*300-g[0]*3600)/1000),
                    initial_dense_payload_sha256=issue['payloads']['dense']['sha256'],
                    common_pixels=int(common.sum()),common_fraction=float(common.mean()),
                    observed_wet_fraction_common=float(np.mean(observed[common]>1)) if common.any() else None,
                    valid_fraction_per_model={name:float(fields['valid'][k].mean()) for k,name in enumerate(MODELS)},
                    departure_float32_max_error_pixels=float(np.max(abs(coords-fields['departure_coordinates']))))
                if record['status']=='undefined_score':record['reason']='undefined_correlation_on_common_support'
                if record['status']=='scored':record['delta_correlation_oracle_minus_frozen']=scores['oracle_total']['correlation']-scores['frozen_total']['correlation']
                stream=BytesIO();np.savez_compressed(stream,forecasts=predictions,
                    departure_coordinates=coords,valid=fields['valid'],common_mask=common)
                raw=stream.getvalue();h=sha256(raw).hexdigest()
                tmp=local.with_suffix('.tmp');tmp.write_bytes(raw);tmp.replace(local)
                pid=fs.put(raw,filename=f'{RUN}_{i:04d}.npz',metadata=dict(**key,sha256=h,
                    model_order=MODELS,units='rain mm/h; departure coordinates pixels',configuration_sha256=manifest['configuration_sha256']))
                record.update(payload_id=pid,payload_sha256=h)
            db.nowcasts.insert_one(record);checkpoint.write_text(json_util.dumps(record,indent=2))
            if i%25==0:print(f'{i:04d}/196 {record["status"]} {time.monotonic()-started:.2f}s',flush=True)
        db.runs.update_one({'_id':RUN},{'$set':dict(status='processed',processed_cases=db.nowcasts.count_documents({'run_id':RUN}))})
        atomic_json(ARCHIVE/'execution.json',dict(status='processed',cases=197,archive=str(ARCHIVE)))
        print('All 197 planned cases processed',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--pilot',action='store_true')
    run(parser.parse_args().pilot)
