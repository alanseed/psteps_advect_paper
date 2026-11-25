#!/usr/bin/env python
"""Independent archive consistency checks and source snapshot for the pilot."""
from hashlib import sha256
from pathlib import Path
import json
import zipfile
import numpy as np
import cv2
import pysteps
import pysteps_param
from psteps_advect.synthetic_lk import ARCHIVE,ROOT
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.spatial_structure import EDGES


def main():
    config=json.loads((ARCHIVE/'experiment.json').read_text());metrics=json.loads((ARCHIVE/'tracking_metrics.json').read_text())
    execution=json.loads((ARCHIVE/'execution.json').read_text())
    for name,expected in execution['sources'].items():
        assert sha256(Path(name).read_bytes()).hexdigest()==expected, 'Execution source changed'
    qa=[]
    for m in range(config['members']):
        path=ARCHIVE/f'member_{m:02d}.npz';checksum=sha256(path.read_bytes()).hexdigest()
        assert checksum==(ARCHIVE/f'member_{m:02d}.sha256').read_text().strip()
        with np.load(path,allow_pickle=False) as a:
            assert a['before_dbr'].shape==(250,250) and a['after_dbr'].shape==(2,250,250)
            assert a['prescribed_velocity'].shape==a['interval_velocity'].shape==(2,250,250)
            for k in ['before_dbr','after_dbr','prescribed_velocity','interval_velocity']:assert np.isfinite(a[k]).all()
            assert float(a['max_inverse_residual_pixels'])<1e-4
        with np.load(ARCHIVE/f'tracks_{m:02d}.npz',allow_pickle=False) as a:
            for condition in config['conditions']:
                shared=None;accepted=None;detected=None
                for setting in config['tracking_settings']:
                    tag=f'{condition}_w{setting["window"]}_l{setting["max_level"]}'
                    xy=a[tag+'_xy'];uv=a[tag+'_uv'];outlier=a[tag+'_outlier'];points=a[tag+'_detected']
                    assert xy.shape==uv.shape and outlier.shape==(len(xy),)
                    assert np.isfinite(xy).all() and np.isfinite(uv).all()
                    if detected is not None:assert np.array_equal(points,detected)
                    detected=points
                    identities=set(map(tuple,xy));keep=set(map(tuple,xy[~outlier]))
                    shared=identities if shared is None else shared&identities
                    accepted=keep if accepted is None else accepted&keep
                for r in metrics:
                    if r['member']==m and r['condition']==condition and r['population'] in ['common','common_accepted']:
                        assert r['n']==len(shared if r['population']=='common' else accepted)
                qa.append(dict(member=m,condition=condition,detected=len(detected),common=len(shared),common_accepted=len(accepted)))
    with np.load(ARCHIVE/'structure_functions.npz',allow_pickle=False) as a:
        assert a['labels'].shape==(config['members']*(2+2*4*4*3),5)
        used=(EDGES[:-1]>=5)&(EDGES[1:]<=100)
        assert not np.isnan(a['curves'][:,used]).any(), 'All fitted bins must support every member'
        missing_unused=int(np.isnan(a['curves'][:,~used]).sum())
    actual_levels={str(w):cv2.buildOpticalFlowPyramid(np.zeros((250,250),np.uint8),(w,w),3)[0] for w in [15,31,61]}
    assert actual_levels=={'15':3,'31':3,'61':2}
    roots={'bom_cases':ROOT/'src', 'scripts':ROOT/'scripts','tests':ROOT/'tests',
        'pysteps_param':Path(pysteps_param.__file__).parent,'pysteps':Path(pysteps.__file__).parent}
    source_hashes={}
    with zipfile.ZipFile(ARCHIVE/'source_snapshot.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for label,root in roots.items():
            for file in sorted(root.rglob('*.py')):
                name=str(Path(label)/file.relative_to(root));data=file.read_bytes();source_hashes[name]=sha256(data).hexdigest();z.writestr(name,data)
    atomic_json(ARCHIVE/'verification.json',dict(status='passed',independent_member_count=config['members'],
        pairs=2*config['members'],tracking_runs=8*config['members'],all_fitted_bins_supported=True,missing_estimates_outside_fitted_range=missing_unused,
        shared_samples=qa,actual_max_pyramid_levels=actual_levels,source_hashes=source_hashes,
        source_zip_sha256=sha256((ARCHIVE/'source_snapshot.zip').read_bytes()).hexdigest()))
    print('Verified all member checksums, finite fields, paired detections, exact common-track identities, numerical truth residuals and lag-bin support.')

if __name__=='__main__':main()
