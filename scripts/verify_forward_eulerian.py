"""Independently reproduce endpoint statistics on native DB fields, including July alignment."""
import json

from bson import decode_all
import numpy as np
from pysteps_param import get_db, get_rainfield_np
from pysteps_param.db.core.state_io import get_oflow_state

from forward_eulerian_curves import ARCH, OUT, STEP, moments


def main():
    db = get_db(target_db='BOM')
    sources = decode_all((ARCH/'source_catalogue.bson').read_bytes())
    manifest = json.loads((ARCH/'manifest.json').read_text())
    ids = sorted({s['metadata']['archive']['storm_id'] for s in sources})
    result = {}
    timing = [s['metadata'] for s in sources if s['status']=='data']
    from collections import Counter
    result['interval_seconds_counts'] = dict(sorted(Counter(int(md['actual_interval_seconds']) for md in timing).items()))
    result['origin_offset_seconds_counts'] = dict(sorted(Counter(int((md['actual_times']['previous'] -
        (md['valid_time']-STEP)).total_seconds()) for md in timing).items()))
    for storm in [ids[0], '6b02748b146d6af5e47fae42']:
        frames = {}
        case = sorted((s for s in sources if s['metadata']['archive']['storm_id']==storm and
                       s['status']=='data'),key=lambda r:r['filename'])
        july = storm != ids[0]
        for r in (case[:2] if july else case):
            md = r['metadata']
            ref = db.client.BOM_advection.pairs.find_one({'_id':md['research_reference']['pair_id']})
            prev, cur = [ref['inputs'][key] for key in ('previous','current')]
            assert cur['filename'] == r['filename']
            origin = prev['metadata']['valid_time']
            assert origin + STEP == cur['metadata']['valid_time']
            d, _ = get_oflow_state(db,r['filename'],expected_method=manifest['method'],
                                   expected_configuration_sha256=manifest['configuration_sha256'])
            before = get_rainfield_np(db,prev['filename'],missing_as_nan=True)[0]
            after = get_rainfield_np(db,cur['filename'],missing_as_nan=True)[0]
            frames[origin] = (d, (before>1) & np.isfinite(after))
            if july:
                assert origin == md['actual_times']['previous']
                with np.load(ARCH/'fields'/(str(r['_id'])+'.npz')) as z:
                    np.testing.assert_allclose(z['oflow'] * .01, d, atol=1e-5)
        pairs, cells, sums = np.zeros(12), np.zeros(12), np.zeros((12,2))
        for t,(d,mask) in frames.items():
            for k in range(1,13):
                if t+k*STEP not in frames:
                    continue
                d2,mask2 = frames[t+k*STEP]
                keep = mask & mask2
                if keep.any():
                    pairs[k-1] += 1
                    cells[k-1] += keep.sum()
                    for c in range(2):
                        diff = d2[c,keep].astype(float) - d[c,keep].astype(float)
                        sums[k-1,c] += .5 * np.dot(diff,diff)/len(diff)
        if july:
            assert pairs[0] == 1
            result['july_first_forward_origins_utc'] = [t.isoformat()+'Z' for t in frames]
            result['july_wet_cells'] = int(cells[0])
            result['july_pair_semivariances'] = sums[0].tolist()
        else:
            with np.load(OUT/'storms'/f'{storm}.npz') as f:
                stats = f['stats'][:,0]
            np.testing.assert_equal(pairs,stats[:,0])
            np.testing.assert_equal(cells,stats[:,1])
            mean_error = (sums-stats[:,2:4])/pairs[:,None]
            assert np.max(np.abs(mean_error)) < 1e-5
            result['independent_storm'] = storm
            result['max_semivariance_difference'] = float(np.max(np.abs(mean_error)))
    for lag in range(1,13):
        d = np.array([[3.]*8,[-4.]*8])*lag
        np.testing.assert_allclose(moments(d), np.array([9.,16.,0.,0.])*lag**2*.00005)
    (OUT/'independent_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__ == '__main__':
    main()
