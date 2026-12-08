"""Check every transfer checkpoint and reconstruct one paired comparison per storm."""
import numpy as np

from verify_lk_selection import independent_analysis
from run_lk_selection_transfer import BANK, ENVIRONMENTS, METHODS, RULE
from check_lk_selection_stages import analyse, digest, forecast, read


def verify_field(z, row, rule):
    xy, uv, rain = z['xy'], z['uv'], z['rain']
    x = np.where(np.isfinite(z['x']), z['x'], rule['median'])
    risk = ((x-rule['mean'])/rule['scale']) @ rule['coef'] + rule['intercept']
    ranked = sorted(range(len(xy)),key=lambda i:(-risk[i],i))
    accepted = sorted(ranked[int(rule['reject']*len(xy)):])
    masks = dict(accepted=accepted, ordinary=np.flatnonzero(~z['outlier']), all_lk=np.arange(len(xy)))
    ref = independent_analysis(xy,z['truth'],rain.shape)
    forecasts = dict(reference=forecast(rain,analyse(xy,z['truth'],rain.shape)),persistence=rain)
    for method, ix in masks.items():
        assert len(ix)==row['scores'][method]['retained']
        solved = independent_analysis(xy[ix],uv[ix]*1000.*1./300.,rain.shape)*.3
        wet = rain>=1
        rmse = np.sqrt(np.sum((solved[:,wet]-ref[:,wet])**2,axis=0).mean())
        np.testing.assert_allclose(rmse,row['scores'][method]['rmse'],atol=1e-10,rtol=0)
        forecasts[method] = forecast(rain,analyse(xy[ix],uv[ix],rain.shape))
    valid = np.isfinite(z['target'])
    for field in forecasts.values():
        valid &= np.isfinite(field)
    assert valid.sum()==row['common_csi_pixels']
    for method, field in forecasts.items():
        for q in (1,5):
            a,b = field[valid]>=q,z['target'][valid]>=q
            h = (a & b).sum()
            result = row['counts'][method][str(q)]
            assert (h,b.sum()-h,a.sum()-h)==tuple(result[k] for k in ('hits','misses','false_alarms'))


def main():
    report = read(BANK/'evaluation.json')
    rows = report['cases']
    assert {(r['environment'],r['block']) for r in rows} == {(e,b) for e in ENVIRONMENTS for b in range(32)}
    assert len(rows)==96
    reconstructed = set()
    for row in rows:
        payload = BANK/(row['case']+'.npz')
        assert digest(payload)==row['payload_sha256']
        if row['exclusions']: continue
        assert set(row['scores'])==set(METHODS)
        with np.load(payload) as z:
            n = len(z['xy'])
            assert [row['scores'][k]['retained'] for k in METHODS]==[n-int(n*.2),int((~z['outlier']).sum()),n]
            if row['environment'] not in reconstructed:
                verify_field(z,row,read(RULE))
                reconstructed.add(row['environment'])
    assert reconstructed==set(ENVIRONMENTS)
    for name in METHODS:
        estimates = []
        for env in ENVIRONMENTS:
            subset = [r for r in rows if r['environment']==env and not r['exclusions']]
            rmse = np.mean([r['scores'][name]['rmse'] for r in subset])
            csi = []
            for q in ('1','5'):
                totals = np.sum([[r['counts'][name][q][k] for k in ('hits','misses','false_alarms')] for r in subset],axis=0)
                csi.append(totals[0]/sum(totals))
            estimates.append([rmse,*csi])
        expected = report['equal_environment'][name]
        np.testing.assert_allclose(np.mean(estimates,axis=0), [expected[k] for k in ('rmse','csi_1','csi_5')])
    print('Verified 96 checkpoint hashes, retained counts, aggregate RMSE and CSI, and paired reconstructions in three transfer storms.')


if __name__=='__main__':
    main()
