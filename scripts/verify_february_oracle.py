"""Verify the oracle benchmark, including unchanged controls and full-domain G inputs."""
from datetime import datetime,timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import shutil
from bson import json_util
import gridfs
import numpy as np
from pysteps.extrapolation.semilagrangian import extrapolate
from pysteps_param import get_db
from pysteps_param_bom_cases.event_lk import FieldCache
from psteps_advect.hierarchical_tracking import lattice
from run_february_oracle import ARCHIVE,SOURCE,RUN,MODELS,CONFIG,initial,inputs


def checksum(p):return sha256(Path(p).read_bytes()).hexdigest()


def main():
    manifest=json.loads((ARCHIVE/'manifest.json').read_text())
    for name,digest in manifest['source_code_sha256'].items():assert checksum(name)==digest
    previous=SOURCE.parent/CONFIG['control_reference_run']
    assert checksum(previous/'manifest.json')==manifest['source_control_manifest_sha256']
    m,slots,source_rows=inputs();db=get_db(target_db='BOM_motion_evolution')
    load=FieldCache(db.client.BOM,m['product'])
    records=list(db.nowcasts.find({'run_id':RUN}).sort('index',1));assert len(records)==197
    assert records[0]['reason']=='initial_motion_or_future_background_unavailable' and not records[0].get('payload_id')
    assert [r['index'] for r in records if not r.get('payload_id')]==[0, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94]
    fs=gridfs.GridFS(db,collection='nowcast_fields');refs=set();max_error=0.;checks=[];unchanged=0
    for i,r in enumerate(records):
        assert r['index']==i and r['target_index']==i+12
        assert (r['target_time']-r['issue_time']).total_seconds()==3600
        assert r['configuration_sha256']==manifest['configuration_sha256']
        local=json_util.loads((ARCHIVE/'cases'/f'{i:04d}.json').read_text());assert local['_id']==r['_id']
        if not r.get('payload_id'):continue
        w,g=initial(i,source_rows)
        np.testing.assert_array_equal(np.array(r['background_m_s']),g[0])
        np.testing.assert_array_equal(np.array(r['analysed_background_sequence_m_s']),g[1:])
        assert r['analysed_background_valid_times']==[source_rows[j]['valid_time'] for j in range(i+1,i+13)]
        assert r['analysed_background_source_pair_ids']==[source_rows[j]['_id'] for j in range(i+1,i+13)]
        assert all(source_rows[j]['actual_interval_seconds']==300 for j in range(i+1,i+13))
        refs.add(r['payload_id']);raw=fs.get(r['payload_id']).read()
        assert sha256(raw).hexdigest()==r['payload_sha256']
        assert raw==(ARCHIVE/'cases'/f'{i:04d}.npz').read_bytes()
        with np.load(BytesIO(raw)) as a:forecast=a['forecasts'];valid=a['valid'];common=a['common_mask'];coords=a['departure_coordinates']
        assert np.array_equal(np.isfinite(forecast),valid)
        old_record=json_util.loads((previous/'cases'/f'{i:04d}.json').read_text())
        old_raw=(previous/'cases'/f'{i:04d}.npz').read_bytes();assert sha256(old_raw).hexdigest()==old_record['payload_sha256']
        with np.load(BytesIO(old_raw)) as a:
            # Identical forecasts/coverage; scores are deliberately recalculated on the new mask.
            np.testing.assert_array_equal(forecast[:2],a['forecasts'][:2])
            np.testing.assert_array_equal(valid[:2],a['valid'][:2])
            np.testing.assert_array_equal(coords[:2],a['departure_coordinates'][:2])
        unchanged+=1
        observed,_=load(slots[i+12]['current'])
        np.testing.assert_array_equal(common,np.isfinite(observed)&valid.all(0))
        assert r['common_pixels']==common.sum() and r['common_fraction']==common.mean()
        for k,name in enumerate(MODELS):
            x=forecast[k][common].astype(float);y=observed[common];stored=r['scores'][name]['correlation']
            if stored is None:assert len(x)<2 or np.var(x)==0 or np.var(y)==0
            else:
                expected=float(np.corrcoef(x,y)[0,1]);error=abs(expected-stored);max_error=max(max_error,error)
                assert error<1e-11
        if i in [1,110,196]:
            grid=lattice(observed.shape)
            _,frozen=extrapolate(None,(w+g[0,:,None,None])/1000,list(range(60,3601,60)),vel_timestep=1,return_displacement=True)
            oracle=np.zeros_like(grid)
            for vector in g[:0:-1]:
                _,oracle=extrapolate(None,(w+vector[:,None,None])/1000,[60,120,180,240,300],vel_timestep=1,
                    displacement_prev=oracle,return_displacement=True)
            for k,reference in [(1,grid+frozen),(3,grid+oracle)]:
                error=float(np.max(abs(coords[k][:,common]-reference[:,common])));assert error<2e-5
                checks.append(dict(index=i,model=MODELS[k],native_departure_max_error_pixels=error))
        if i%150==0:print('Verified',i,flush=True)
    orphans=sum(z['_id'] not in refs for z in db['nowcast_fields.files'].find({'metadata.run_id':RUN}));assert orphans==0
    report=dict(status='passed',verified_utc=datetime.now(timezone.utc).isoformat(),run_id=RUN,
        planned_issues=197,scored_issues=sum(r['status']=='scored' for r in records),unavailable_initial_motion=sum(r['status']=='unavailable' for r in records),
        frozen_control_forecasts_exactly_match_experiment2=unchanged,
        full_domain_analysed_background_sequence_verified=True,interval_seconds=300,
        future_information_deliberately_used_by_oracle_arms=True,
        score_recomputation_max_absolute_error=max_error,native_departure_checks=checks,orphan_payloads=orphans,
        source_experiments_unchanged=all(db.runs.find_one({'_id':name})['status']=='complete' for name in [CONFIG['source_run'],CONFIG['control_reference_run']]),
        limitation='Retrospective benchmark; not operational skill or a strict mathematical upper bound')
    assert report['source_experiments_unchanged']
    (ARCHIVE/'verification.json').write_text(json.dumps(report,indent=2)+'\n');shutil.copy2(__file__,ARCHIVE/'verify_source.py')
    db.runs.update_one({'_id':RUN},{'$set':dict(status='verified',verification=report)})
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
