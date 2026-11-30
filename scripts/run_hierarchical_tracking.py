"""Freeze and run Experiment 1 on July; resumable pairs, isolated MongoDB outputs."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import inspect
import json
from pathlib import Path
import shutil
import time
import fcntl

import bson
from bson import ObjectId, json_util
import cv2
import gridfs
import numpy as np
from scipy.spatial import cKDTree
from pysteps_param import get_db
from pysteps_param.advection import _sparse_lk, _kriging, kriged_lk
from pysteps_param.advection.kriged_lk import matern_ok_parameters
from pysteps_param_bom_cases.event_lk import (CATALOGUE_PROJECTION, FieldCache, file_identity,
                                             research_lk_parameters, atomic_json)
from pysteps_param_bom_cases.research_store import digest
from psteps_advect import hierarchical_tracking as ht

ROOT=Path(__file__).resolve().parents[1]
STORM='6b02748b146d6af5e47fae42'
RUN='e1_hierarchical_july_v1'
ARCHIVE=Path.home()/'data/alan/psteps_advect_data/runs/motion_evolution'/RUN
POINTS={'A':(108,161),'B':(7,67)}
MAP_INDICES=[1,97,241,385,529,673,809]


def checksum(path):return sha256(Path(path).read_bytes()).hexdigest()


def encode(arrays):
    buffer=BytesIO();np.savez_compressed(buffer,**arrays);return buffer.getvalue()


def freeze(db,archive):
    code=[Path(__file__),Path(inspect.getfile(ht)),Path(inspect.getfile(_sparse_lk)),
          Path(inspect.getfile(_sparse_lk.track_features)),Path(inspect.getfile(_sparse_lk.detect_outliers)),
          Path(inspect.getfile(_sparse_lk.morph_opening)),Path(inspect.getfile(_sparse_lk.feature.get_method('shitomasi'))),
          Path(inspect.getfile(_kriging)),Path(inspect.getfile(kriged_lk)),Path(inspect.getfile(FieldCache))]
    if (archive/'manifest.json').exists():
        manifest=json.loads((archive/'manifest.json').read_text())
        for name,value in manifest['source_sha256'].items():
            if checksum(name)!=value:raise ValueError('Frozen code changed: '+name)
        if checksum(archive/'inputs.bson')!=manifest['input_snapshot_sha256']:
            raise ValueError('Frozen input snapshot changed')
        slots=bson.BSON((archive/'inputs.bson').read_bytes()).decode()['slots']
        return manifest,slots
    domain=db.config.find_one({'kind':'domain','name':'syd_1km'})
    product=db.config.find_one({'kind':'analysis','domain':'syd_1km','product':'qpe'})
    event=db.storms.find_one({'_id':ObjectId(STORM)})
    old=json.loads((ROOT/'figs/e1_july_motion_timeseries.json').read_text())
    global_path=Path(old['source_archive'])/'per_time.jsonl'
    assert checksum(global_path)==old['source_sha256']['per_time.jsonl']
    globals={datetime.fromisoformat(r['valid_time']):r for line in global_path.open()
             if (r:=json.loads(line))['storm_id']==STORM}
    from datetime import timedelta
    times=[event['start']+i*timedelta(minutes=5) for i in range(810)]
    assert times[-1]==event['end'] and len(globals)==810
    from pysteps_param import make_nc_name
    slots=[]
    for t in times:
        pair={k:file_identity(db.field_catalogue.find_one({'filename':make_nc_name('syd_1km','qpe',tt,None,None)},
             CATALOGUE_PROJECTION)) for k,tt in [('current',t),('previous',t-timedelta(minutes=5))]}
        e1=globals[t]
        slots.append(dict(valid_time=t,**pair,global_motion=e1['global_motion'],
            actual_interval_seconds=e1['actual_interval_seconds'],actual_times=e1['actual_times'],
            global_source_document_id=e1['_id'],global_source_document_sha256=e1['document_sha256']))
    archive.mkdir(parents=True,exist_ok=True)
    (archive/'source').mkdir();(archive/'pairs').mkdir()
    snapshot=bson.BSON.encode(dict(slots=slots))
    (archive/'inputs.bson').write_bytes(snapshot)
    transformer=FieldCache(db,product).transformer
    code.append(Path(inspect.getfile(type(transformer))))
    code=list(dict.fromkeys(code))
    hashes={str(p):checksum(p) for p in code}
    for i,p in enumerate(code):shutil.copy2(p,archive/'source'/f'{i:02d}_{p.name}')
    manifest=dict(run_id=RUN,created_utc=datetime.now(timezone.utc).isoformat(),
        source_database='BOM',output_database='BOM_motion_evolution',storm_id=STORM,
        domain=domain,product=product,lk=research_lk_parameters(),ok=matern_ok_parameters(),
        source_sha256=hashes,input_snapshot_sha256=sha256(snapshot).hexdigest(),
        global_source_path=str(global_path),global_source_sha256=checksum(global_path),
        points=POINTS,map_indices=MAP_INDICES,planned_slots=len(slots),
        support_rule='accepted outlier test AND strict bilinear endpoints AND both observed base patches',
        interpolation='bilinear transformed image; all contributing source pixels observed; NaN outside',
        arms=['uncompensated_backward','hierarchical_backward'],tracking_direction='current_to_previous',
        residual_mean_constraint='none',background_missing='unavailable; no fallback',
        sparse_units='native backward pixels and explicitly named forward-equivalent m/s',
        dense_units='forward-equivalent m/s and native backward pixels',
        development_only=True)
    # Configuration identity excludes creation time, includes source and input snapshots.
    manifest['configuration_sha256']=digest({k:v for k,v in manifest.items() if k!='created_utc'})
    atomic_json(archive/'manifest.json',manifest)
    return json.loads((archive/'manifest.json').read_text()),slots


def point_values(rain,dense,sparse,g,seconds,pixel):
    result={}
    for name,(row,col) in POINTS.items():
        value=float(rain[row,col]);d=dict(rain_mm_h=value if np.isfinite(value) else None,
            rain_gt_1=bool(value>1) if np.isfinite(value) else None)
        for arm in ['raw','hier']:
            field=dense.get(arm+'_residual_forward_equivalent_m_s')
            for quantity in ['residual','total']:
                v=dense.get(arm+'_'+quantity+'_forward_equivalent_m_s')
                for j,c in enumerate(['u','v']):d[arm+'_'+quantity+'_'+c]=float(v[j,row,col]) if v is not None else None
            xy=sparse.get(arm+'_xy',np.empty((0,2)))
            accepted=sparse.get(arm+'_accepted_mask',np.zeros(0,bool))
            d[arm+'_nearest_lk_km']=float(np.linalg.norm(xy[accepted]-[col,row],axis=1).min()*pixel/1000) if accepted.any() else None
        result[name]=d
    return result


def process(i,slot,load,manifest):
    d=manifest['domain'];pixel=d['p_size'];shape=(d['n_rows'],d['n_cols'])
    rain,current=load(slot['current']) if slot['current'] and slot['current']['status'] in ['data','zero'] else (np.full(shape,np.nan),None)
    result=dict(index=i,valid_time=slot['valid_time'],global_motion=slot['global_motion'],
        global_source_document_id=slot['global_source_document_id'],actual_interval_seconds=slot['actual_interval_seconds'],
        input_sha256=digest(slot),status='unavailable',reason=None,arms={},metrics={})
    sparse={};dense={};seconds=slot['actual_interval_seconds'];g=np.zeros(2)
    if current is None or not slot['previous'] or slot['previous']['status'] not in ['data','zero']:
        result['reason']='missing_or_uncatalogued_input'
    elif not slot['global_motion']['credible'] or not seconds or seconds<=0:
        result['reason']='missing_noncredible_global_or_invalid_interval'
    else:
        _,previous=load(slot['previous'])
        g=np.array(slot['global_motion']['displacement_xy_pixels'],float)
        np.testing.assert_allclose(g*pixel/seconds,[slot['global_motion']['u'],slot['global_motion']['v']],atol=1e-10)
        for arm,compensated in [('raw',False),('hier',True)]:
            arrays,summary=ht.track(previous,current,g,seconds,pixel,manifest['lk'],compensated=compensated)
            sparse.update({arm+'_'+k:v for k,v in arrays.items()})
            result['arms'][arm]=summary
            fields=ht.reconstruct(arrays,shape,pixel,seconds,g,manifest['ok'])
            if fields:
                dense.update({arm+'_'+k:v.astype(np.float32) for k,v in fields.items()})
                accepted=arrays['accepted_mask'];r=arrays['residual_forward_equivalent_m_s'][accepted]
                summary['residual_mean_m_s']=r.mean(0).tolist()
                summary['residual_sd_m_s']=r.std(0).tolist()
                summary['dense_residual_mean_m_s']=fields['residual_forward_equivalent_m_s'].mean((1,2)).tolist()
                summary['dense_residual_sd_m_s']=fields['residual_forward_equivalent_m_s'].std((1,2)).tolist()
        predictions={'global':ht.align_previous(previous,g)}
        for arm in ['raw','hier']:
            if arm+'_total_backward_pixels' in dense:
                predictions[arm]=ht.pullback(previous,ht.lattice(shape)+dense[arm+'_total_backward_pixels'])
        if len(predictions)==3:
            common=np.isfinite(current)&np.logical_and.reduce([np.isfinite(z) for z in predictions.values()])
            result['metrics']['common_pixels']=int(common.sum())
            for arm,z in predictions.items():
                result['metrics'][arm+'_alignment_mse_dbr']=float(np.mean((z[common]-current[common])**2)) if common.any() else None
        result['status']='data' if 'hier_total_backward_pixels' in dense else 'unavailable'
        result['reason']=None if result['status']=='data' else 'no_supported_hierarchical_vectors'
    result['points']=point_values(rain,dense,sparse,g,seconds,pixel)
    return result,sparse,dense


def run(indices=None):
    cv2.setNumThreads(1)
    db=get_db(target_db='BOM');output=db.client.BOM_motion_evolution
    ARCHIVE.mkdir(parents=True,exist_ok=True)
    with (ARCHIVE/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        manifest,slots=freeze(db,ARCHIVE)
        source_hash=manifest['configuration_sha256']
        prior=output.runs.find_one({'_id':RUN})
        if prior and prior['configuration_sha256']!=source_hash:raise ValueError('Run identity conflict')
        output.runs.update_one({'_id':RUN},{'$setOnInsert':dict(configuration_sha256=source_hash,
            manifest=manifest,status='prepared',created_utc=datetime.now(timezone.utc))},upsert=True)
        output.events.update_one({'run_id':RUN,'storm_id':STORM},{'$setOnInsert':dict(
            start=slots[0]['valid_time'],end=slots[-1]['valid_time'],planned_slots=len(slots))},upsert=True)
        fs={k:gridfs.GridFS(output,collection=k+'_oflow') for k in ['sparse','dense']}
        load=FieldCache(db,manifest['product'])
        output.runs.update_one({'_id':RUN},{'$set':dict(status='running',updated_utc=datetime.now(timezone.utc))})
        todo=list(range(len(slots))) if indices is None else indices
        for i in todo:
            slot=slots[i];key=dict(run_id=RUN,storm_id=STORM,valid_time=slot['valid_time'])
            checkpoint=ARCHIVE/'pairs'/f'{i:04d}.json'
            record=output.pairs.find_one(key)
            if record:
                assert record['input_sha256']==digest(slot) and record['configuration_sha256']==source_hash
                for bucket,ref in record.get('payloads',{}).items():
                    path=ARCHIVE/'pairs'/f'{i:04d}_{bucket}.npz'
                    raw=path.read_bytes() if path.exists() else fs[bucket].get(ref['id']).read()
                    assert sha256(raw).hexdigest()==ref['sha256']
                    if not path.exists():path.write_bytes(raw)
                if not checkpoint.exists():checkpoint.write_text(json_util.dumps(record,indent=2))
                continue
            # Current frozen identities are checked even if a pair has no motion.
            for field in ['previous','current']:
                r=slot[field]
                if r is not None:
                    live=db.field_catalogue.find_one({'filename':r['filename']},CATALOGUE_PROJECTION)
                    assert digest(file_identity(live))==digest(r),'Frozen source changed'
            started=time.monotonic()
            record,sparse,dense=process(i,slot,load,manifest)
            record.update(key,configuration_sha256=source_hash,payloads={},created_utc=datetime.now(timezone.utc),
                coordinate_convention='current_origin_x_column_y_row; rows_increase_projected_y',
                vector_stage='backward_pre_decluster; accepted requires outlier+base_patch_support')
            for bucket,arrays in [('sparse',sparse),('dense',dense)]:
                if not arrays:continue
                raw=encode(arrays);h=sha256(raw).hexdigest()
                path=ARCHIVE/'pairs'/f'{i:04d}_{bucket}.npz'
                tmp=path.with_suffix('.tmp');tmp.write_bytes(raw);tmp.replace(path)
                pid=fs[bucket].put(raw,filename=f'{RUN}_{i:04d}_{bucket}.npz',metadata=dict(
                    **key,sha256=h,tracking_direction='current_to_previous',
                    coordinate_convention=record['coordinate_convention'],configuration_sha256=source_hash))
                record['payloads'][bucket]=dict(id=pid,sha256=h,array_names=sorted(arrays))
            # Publish only after all payloads exist; a checkpoint is never evidence of an unpublished pair.
            output.pairs.insert_one(record)
            if dense:
                output.reconstructions.update_one(key,{'$setOnInsert':dict(status=record['status'],
                    dense_payload_id=record['payloads']['dense']['id'],
                    dense_payload_sha256=record['payloads']['dense']['sha256'],configuration_sha256=source_hash)},upsert=True)
            checkpoint.write_text(json_util.dumps(record,indent=2))
            print(f'{i:04d} {slot["valid_time"]} {record["status"]} '+
                  ' '.join(f'{k}={v["counts"]["accepted_supported"]}' for k,v in record['arms'].items())+
                  f' {time.monotonic()-started:.2f}s',flush=True)
        n=output.pairs.count_documents({'run_id':RUN})
        status='processed' if n==len(slots) else 'pilot_processed'
        output.runs.update_one({'_id':RUN},{'$set':dict(status=status,processed_pairs=n,updated_utc=datetime.now(timezone.utc))})
        atomic_json(ARCHIVE/'execution.json',dict(status=status,processed_pairs=n,archive=str(ARCHIVE),
                    configuration_sha256=source_hash))
        print(json.dumps(dict(status=status,processed_pairs=n,archive=str(ARCHIVE))),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--indices',help='Comma-separated pilot indices; omit to process/resume all slots')
    args=p.parse_args();run([int(x) for x in args.indices.split(',')] if args.indices else None)
