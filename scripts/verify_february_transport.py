"""Independent correlation recomputation and native departure checks, Experiment 2."""
from datetime import datetime,timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import shutil
import bson
from bson import json_util
import gridfs
import numpy as np
from pysteps.extrapolation.semilagrangian import extrapolate
from pysteps_param import get_db
from pysteps_param_bom_cases.event_lk import FieldCache
from psteps_advect.hierarchical_tracking import lattice
from run_february_transport import ARCHIVE,SOURCE,RUN,MODELS,CONFIG,initial,inputs


def checksum(p):return sha256(Path(p).read_bytes()).hexdigest()


def main():
    manifest=json.loads((ARCHIVE/'manifest.json').read_text())
    for name,digest in manifest['source_code_sha256'].items():assert checksum(name)==digest
    m,slots,source_rows=inputs();db=get_db(target_db='BOM_motion_evolution')
    load=FieldCache(db.client.BOM,m['product'])
    records=list(db.nowcasts.find({'run_id':RUN}).sort('index',1));assert len(records)==197
    assert records[0]['reason']=='initial_motion_unavailable' and records[0].get('payload_id') is None
    assert [r['index'] for r in records if not r.get('payload_id')]==[0, 94]
    fs=gridfs.GridFS(db,collection='nowcast_fields');refs=set();max_score_error=0.;sample_checks=[]
    for i,r in enumerate(records):
        assert r['index']==i and r['target_index']==i+12
        assert (r['target_time']-r['issue_time']).total_seconds()==3600
        assert r['configuration_sha256']==manifest['configuration_sha256']
        checkpoint=json_util.loads((ARCHIVE/'cases'/f'{i:04d}.json').read_text())
        assert checkpoint['_id']==r['_id']
        if not r.get('payload_id'):continue
        refs.add(r['payload_id']);raw=fs.get(r['payload_id']).read()
        assert sha256(raw).hexdigest()==r['payload_sha256']
        assert raw==(ARCHIVE/'cases'/f'{i:04d}.npz').read_bytes()
        with np.load(BytesIO(raw),allow_pickle=False) as a:
            forecasts=a['forecasts'];valid=a['valid'];common=a['common_mask'];coordinates=a['departure_coordinates']
        assert np.array_equal(np.isfinite(forecasts),valid)
        observed,_=load(slots[i+12]['current'])
        np.testing.assert_array_equal(common,np.isfinite(observed)&valid.all(0))
        assert r['common_pixels']==common.sum() and r['common_fraction']==common.mean()
        for k,name in enumerate(MODELS):
            # NumPy covariance implementation, independently of the scoring function.
            x=forecasts[k][common].astype(float);y=observed[common]
            stored=r['scores'][name]['correlation']
            if stored is None:
                assert len(x)<2 or np.var(x)==0 or np.var(y)==0
            else:
                expected=float(np.corrcoef(x,y)[0,1])
                error=abs(expected-stored);max_score_error=max(max_score_error,error)
                assert error<1e-11
            assert r['scores'][name]['n']==common.sum()
        if i in [1,110,196]:
            w,g=initial(i,source_rows);grid=lattice(observed.shape)
            velocity=(w+g[:,None,None])/1000
            _,frozen=extrapolate(None,velocity,list(range(60,3601,60)),vel_timestep=1,return_displacement=True)
            _,moving=extrapolate(None,w/1000,list(range(60,3601,60)),vel_timestep=1,
                displacement_prev=-np.broadcast_to(g[:,None,None]*3.6,(2,250,250)).copy(),return_displacement=True)
            for k,reference in [(1,grid+frozen),(2,grid+moving)]:
                error=float(np.max(abs(coordinates[k][:,common]-reference[:,common])))
                assert error<2e-5
                sample_checks.append(dict(index=i,model=MODELS[k],native_departure_max_error_pixels=error))
        if i%150==0:print('Verified',i,flush=True)
    orphans=sum(r['_id'] not in refs for r in db['nowcast_fields.files'].find({'metadata.run_id':RUN}))
    assert orphans==0
    scored=sum(r['status']=='scored' for r in records);assert scored>0
    source_run=db.runs.find_one({'_id':CONFIG['source_run']});assert source_run['status']=='complete'
    report=dict(status='passed',verified_utc=datetime.now(timezone.utc).isoformat(),run_id=RUN,
        planned_issues=197,scored_issues=scored,unavailable_initial_motion=sum(r['status']=='unavailable' for r in records),
        undefined_score_issues=sum(r['status']=='undefined_score' for r in records),payload_hashes='all passed',
        score_recomputation_max_absolute_error=max_score_error,native_departure_checks=sample_checks,
        orphan_payloads=orphans,source_experiment_status_unchanged=True,
        limitation='Single replication-event paired comparison; overlapping forecast cases are not independent')
    (ARCHIVE/'verification.json').write_text(json.dumps(report,indent=2)+'\n');shutil.copy2(__file__,ARCHIVE/'verify_source.py')
    db.runs.update_one({'_id':RUN},{'$set':dict(status='verified',verification=report)})
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
