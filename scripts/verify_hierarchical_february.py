"""Independent publication, coordinate, support and kriging checks for Experiment 1."""
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import bson
from bson import json_util
import gridfs
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import gamma,kv
from scipy.ndimage import minimum_filter,map_coordinates
from pysteps_param import get_db
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param_bom_cases.event_lk import FieldCache
from run_hierarchical_february import ARCHIVE,RUN,POINTS


def correlation(distance,settings):
    nu=settings['smoothness'];z=np.sqrt(2*nu)*distance/settings['scale_km']
    answer=np.ones_like(z);good=z>0
    answer[good]=2**(1-nu)/gamma(nu)*z[good]**nu*kv(nu,z[good])
    return answer


def independent_predict(xy,values,targets,settings):
    matrix=correlation(cdist(xy,xy),settings)
    matrix+=np.eye(len(xy))*(settings['nugget_to_sill_ratio']+settings['diagonal_jitter'])
    system=np.block([[matrix,np.ones((len(xy),1))],[np.ones((1,len(xy))),np.zeros((1,1))]])
    coef=np.linalg.solve(system,np.vstack([values,np.zeros((1,2))]))
    return correlation(cdist(targets,xy),settings)@coef[:-1]+coef[-1]


def main():
    m=json.loads((ARCHIVE/'manifest.json').read_text())
    slots=bson.BSON((ARCHIVE/'inputs.bson').read_bytes()).decode()['slots']
    assert sha256((ARCHIVE/'inputs.bson').read_bytes()).hexdigest()==m['input_snapshot_sha256']
    for path,digest in m['source_sha256'].items():assert sha256(Path(path).read_bytes()).hexdigest()==digest
    assert sha256(Path(m['global_source_path']).read_bytes()).hexdigest()==m['global_source_sha256']
    original=bson.BSON(Path(m['global_source_path']).read_bytes()).decode()['records']
    from pysteps_param_bom_cases.research_store import digest
    for slot,record in zip(slots,original):
        assert slot['global_source_document_sha256']==digest(record)
        assert slot['valid_time']==record['valid_time']
        assert slot['global_motion']==record['global_motion']
    source=get_db(target_db='BOM');db=source.client.BOM_motion_evolution
    fs={k:gridfs.GridFS(db,collection=k+'_oflow') for k in ['sparse','dense']}
    docs=list(db.pairs.find({'run_id':RUN}).sort('valid_time',1))
    assert len(docs)==len(slots)==209
    assert len({d['valid_time'] for d in docs})==209
    assert docs[0]['status']=='unavailable' and docs[0]['reason']=='missing_or_uncatalogued_input'
    assert [i for i,r in enumerate(docs) if r['status']!='data']==[0,94]
    valid=0;referenced={k:set() for k in fs};max_composition_error=0.;max_dense_error=0.
    sample_results=[];load=FieldCache(source,m['product']);yy,xx=np.indices((250,250),dtype=float)
    for i,d in enumerate(docs):
        assert d['valid_time']==slots[i]['valid_time'] and d['index']==i
        assert d['configuration_sha256']==m['configuration_sha256']
        local=json_util.loads((ARCHIVE/'pairs'/f'{i:04d}.json').read_text())
        assert local['_id']==d['_id']
        z={}
        for bucket,ref in d['payloads'].items():
            raw=fs[bucket].get(ref['id']).read();referenced[bucket].add(ref['id'])
            assert sha256(raw).hexdigest()==ref['sha256']
            assert raw==(ARCHIVE/'pairs'/f'{i:04d}_{bucket}.npz').read_bytes()
            with np.load(BytesIO(raw),allow_pickle=False) as a:
                assert sorted(a.files)==ref['array_names'];z[bucket]=dict(a)
        if d['status']!='data':
            assert not d['payloads'] if i==0 else True
            continue
        valid+=1;g=np.array(d['global_motion']['displacement_xy_pixels']);dt=d['actual_interval_seconds']
        for arm in ['raw','hier']:
            a=z['sparse'];dense=z['dense'];xy=a[arm+'_xy'];native=a[arm+'_native_backward_pixels']
            total_b=a[arm+'_total_backward_pixels'];res_b=a[arm+'_residual_backward_pixels']
            np.testing.assert_allclose(total_b,native-g if arm=='hier' else native,atol=1e-12)
            np.testing.assert_allclose(res_b,total_b+g,atol=1e-12)
            np.testing.assert_allclose(a[arm+'_total_forward_equivalent_m_s'],-total_b*1000/dt,atol=1e-12)
            np.testing.assert_allclose(a[arm+'_residual_forward_equivalent_m_s'],-res_b*1000/dt,atol=1e-12)
            keep=a[arm+'_accepted_mask'];assert keep.sum()==d['arms'][arm]['counts']['accepted_supported']
            assert np.all(~a[arm+'_outlier_mask'][keep])
            assert np.all(a[arm+'_base_patch_valid'][keep]&a[arm+'_endpoint_valid'][keep])
            v=dense[arm+'_total_forward_equivalent_m_s'];w=dense[arm+'_residual_forward_equivalent_m_s']
            error=np.max(abs(v.astype(float)-w.astype(float)-g[:,None,None]*1000/dt))
            max_dense_error=max(max_dense_error,float(error));assert error<1e-5
            error=np.max(abs(dense[arm+'_total_backward_pixels'].astype(float)+v.astype(float)*dt/1000))
            max_composition_error=max(max_composition_error,float(error));assert error<3e-6
            for point,(row,col) in POINTS.items():
                for j,c in enumerate(['u','v']):
                    assert d['points'][point][arm+'_total_'+c]==float(v[j,row,col])
                direct=np.min(np.sqrt((xy[keep,0]-col)**2+(xy[keep,1]-row)**2))
                assert abs(direct-d['points'][point][arm+'_nearest_lk_km'])<1e-10
        if i in [1,110,208]:
            _,before=load(slots[i]['previous']);_,current=load(slots[i]['current'])
            # Independent bilinear alignment, without calling the experiment helper.
            coords=np.stack([yy-g[1],xx-g[0]])
            aligned=map_coordinates(before,coords,order=1,mode='constant',cval=np.nan,prefilter=False)
            for arm,target in [('raw',before),('hier',aligned)]:
                fresh=extract_sparse_vectors(np.stack([current,target]),parameters=m['lk'])
                for key,value in [('xy',fresh.xy),('native_backward_pixels',fresh.uv),('outlier_mask',fresh.outlier_mask)]:
                    np.testing.assert_array_equal(value,z['sparse'][arm+'_'+key])
                a=z['sparse'];keep=a[arm+'_accepted_mask'];xy=a[arm+'_xy'][keep]
                prediction=independent_predict(xy,a[arm+'_residual_forward_equivalent_m_s'][keep],
                    np.array([[col,row] for row,col in POINTS.values()]),m['ok'])
                actual=np.array([z['dense'][arm+'_residual_forward_equivalent_m_s'][:,row,col] for row,col in POINTS.values()])
                discrepancy=float(np.max(abs(actual-prediction)))
                assert discrepancy<1e-4
                sample_results.append(dict(index=i,arm=arm,accepted=int(keep.sum()),
                    independent_kriging_point_max_error_m_s=discrepancy,fresh_sparse_extraction_exact=True))
        if i%150==0:print('Verified',i,flush=True)
    orphans={bucket:sum(d['_id'] not in referenced[bucket] for d in db[bucket+'_oflow.files'].find({'metadata.run_id':RUN})) for bucket in fs}
    assert all(n==0 for n in orphans.values())
    report=dict(status='passed',verified_utc=datetime.now(timezone.utc).isoformat(),run_id=RUN,
        slots=209,data_pairs=valid,missing_pairs=209-valid,payload_sha256='all database and local payloads passed',
        source_and_configuration_hashes_verified=True,point_wet_counts={p:sum(r['points'][p]['rain_gt_1'] is True for r in docs) for p in POINTS},
        dense_float32_recomposition_max_error_m_s=max_dense_error,
        dense_float32_departure_identity_max_error_pixels=max_composition_error,
        independent_sample_checks=sample_results,orphans=orphans,source_database_writes=False,
        limitation='Development-event and numerical verification; not independent motion truth or forecast skill')
    (ARCHIVE/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (ARCHIVE/'verify_source.py').write_bytes(Path(__file__).read_bytes())
    db.runs.update_one({'_id':RUN},{'$set':dict(status='verified',verification=report)})
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
