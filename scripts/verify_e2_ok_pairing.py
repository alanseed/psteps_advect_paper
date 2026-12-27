#!/usr/bin/env python
"""Verify paired rain/seeds and normalized motion against the preceding E2 run."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np

from psteps_advect.cases_io import atomic_json
from psteps_advect.e2_sources import checksum


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--parent',type=Path,required=True)
    args=parser.parse_args()
    new=json.loads((args.archive/'experiment.json').read_text())
    old=json.loads((args.parent/'experiment.json').read_text())
    for key in ['jobs','betas','interval_seconds','pixel_metres','shape','widths','renderer',
                'boundary_rule','rainfall_placement','tracking_direction']:
        assert new[key]==old[key], key
    assert new['sources']['environments']==old['sources']['environments']
    assert new['sources']['lk_parameters']==old['sources']['lk_parameters']
    records=[];maximum=0.
    for job in new['jobs']:
        prefix=f'e{job["environment"]}_m{job["block"]:03d}_b2.3_a'
        keys=[prefix+f'{c["amplitudes"][0]:.2f}' for c in [old,new]]
        paths=[root/'pairs'/(key+'.npz') for root,key in zip([args.parent,args.archive],keys)]
        for path in paths:
            assert checksum(path)==json.loads(path.with_suffix('.json').read_text())['payload_sha256']
        with np.load(paths[0],allow_pickle=False) as a, np.load(paths[1],allow_pickle=False) as b:
            for key in ['raw_generator_dbr','before_dbr']:
                np.testing.assert_array_equal(a[key],b[key])
            normalized=[]
            for arrays,c in [(a,old),(b,new)]:
                mean=np.array(c['sources']['mean_velocity_m_s'])[:,None,None]
                sd=np.array(c['sources']['sd_reference_m_s'])[:,None,None]*c['amplitudes'][0]
                normalized.append((arrays['prescribed_velocity']-mean)/sd)
            difference=float(np.max(abs(normalized[0]-normalized[1])))
            assert difference<1e-12
            maximum=max(maximum,difference)
        records.append(dict(environment=job['environment'],block=job['block'],
                            payload_sha256=[checksum(p) for p in paths]))
    result=dict(passed=True,blocks=len(records),rainfall_identical=True,seeds_identical=True,
        lk_settings_identical=True,renderer_and_support_settings_identical=True,
        maximum_normalized_motion_difference=maximum,
        parent=str(args.parent),parent_experiment_sha256=checksum(args.parent/'experiment.json'),
        experiment_sha256=checksum(args.archive/'experiment.json'),source_sha256=checksum(__file__),records=records)
    atomic_json(args.archive/'paired_predecessor_verification.json',result)
    shutil.copyfile(__file__,args.archive/'paired_predecessor_verification_source.py')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))


if __name__=='__main__':
    main()
