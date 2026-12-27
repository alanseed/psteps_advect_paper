#!/usr/bin/env python
"""Read back the four-case observation/pyramid audit without rerunning E5."""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np

from psteps_advect.e2_sources import checksum
from psteps_advect.uint8_tracking import encode_pair
from pysteps_param.transformer import DBTransformer
from pysteps_param.advection.sparse import prepare_lk_images


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True)
    p=parser.parse_args().archive
    config=json.loads((p/'experiment.json').read_text());cases=json.loads((p/'cases.json').read_text())
    rows=json.loads((p/'counterfactuals.json').read_text())
    assert checksum(p/'diagnostics.npz')==config['payload_sha256']
    for name,expected in config['source_hashes'].items():assert checksum(Path(name))==expected
    pilot=json.loads((Path(config['pilot'])/'experiment.json').read_text())
    assert checksum(Path(config['pilot'])/'experiment.json')==config['pilot_config_sha256']
    for case in cases:
        source=next(s for s in pilot['inputs'] if s['key']==case['key'])
        assert checksum(Path(source['path']))==source['sha256']
        with np.load(source['path']) as z:
            assert not np.isinf(z['before_dbr']).any() and not np.isinf(z['after_dbr']).any()
    range_rows=[];transformer=DBTransformer(threshold=1.)
    for source in pilot['inputs']:
        assert checksum(Path(source['path']))==source['sha256']
        with np.load(source['path']) as z:raw=[z['after_dbr'],z['before_dbr']]
        observed=[transformer.transform(transformer.inverse_transform(a)) for a in raw]
        for a,b in zip(raw,observed):np.testing.assert_array_equal(np.isfinite(a),np.isfinite(b))
        prepared=prepare_lk_images(np.stack(observed),parameters=pilot['lk_parameters'])
        independent,_=encode_pair(prepared,'independent');shared,_=encode_pair(prepared,'shared_pair')
        range_rows.append(dict(key=source['key'],condition=source['condition'],
            minima=[float(im.min()) for im in prepared],maxima=[float(im.max()) for im in prepared],
            encoded_images_identical=all(np.array_equal(a,b) for a,b in zip(independent,shared))))
    (p/'all72_observed_range_audit.json').write_text(json.dumps(range_rows,indent=2)+'\n')
    identical={condition:sum(r['encoded_images_identical'] for r in range_rows if r['condition']==condition) for condition in ['transport','evolving']}
    comparisons=[]
    with np.load(p/'diagnostics.npz',allow_pickle=False) as z:
        for row in rows:
            prefix=f'{row["key"]}__{row["representation"]}__{row["selection"]}__{row["method"]}__l{row["max_level"]}__'
            use=z[prefix+'eligible'];error=z[prefix+'error_m_s']
            assert int(use.sum())==row['total']['n']
            measured=float(np.sqrt(np.mean(np.sum(error[use]**2,axis=1))))
            np.testing.assert_allclose(measured,row['total']['vector_rmse'],atol=1e-10)
            accept=use&~z[prefix+'outlier']
            np.testing.assert_allclose(np.sqrt(np.mean(np.sum(error[accept]**2,axis=1))),row['accepted']['vector_rmse'],atol=1e-10)
        for case in cases:
            for im in case['observed_image_statistics']:
                assert im['minimum_dbr']==-.1
            # The previous/field-12 marginal maximum equals the coded Normal
            # quantile cap. Transport may reduce the later image's maximum.
            np.testing.assert_allclose(case['native_image_statistics'][1]['maximum_dbr'],case['normal_quantile_upper_dbr'],atol=1e-12)
            if not case['key'].endswith('evolving'):continue
            prefix=[case['key']+'__native__frozen__shared_pair__l'+str(i)+'__' for i in range(4)]
            common=np.logical_and.reduce([z[t+'eligible'] for t in prefix])
            values=[float(np.sqrt(np.mean(np.sum(z[t+'error_m_s'][common]**2,axis=1)))) for t in prefix]
            comparisons.append(dict(key=case['key'],matched_locations=int(common.sum()),max_levels=[0,1,2,3],vector_rmse_m_s=values))
    (p/'matched_pyramid_comparison.json').write_text(json.dumps(comparisons,indent=2)+'\n')
    (p/'verification.json').write_text(json.dumps(dict(passed=True,cases=4,diagnostic_runs=len(rows),native_reproductions=8,
        all_own_population_errors_verified=True,source_and_payload_hashes_verified=True,
        normal_quantile_upper_limits_verified=True,no_infinite_input_values=True,
        observed_independent_vs_shared_identical_pairs=identical,
        matched_pyramid_comparison=True),indent=2)+'\n')
    shutil.copyfile(__file__,p/'readback_source.py')
    print(json.dumps(comparisons,indent=2))


if __name__=='__main__':main()
