"""Read back the banked Stage 3 run and independently reconstruct selected fields."""
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import kv, gamma

from lk_selection_features import ROOT
from check_lk_selection_stages import digest

REPORT = Path(__file__).resolve().parents[1] / 'docs/lk_selection_stage3.json'


def covariance(distance):
    nu = .23
    z = np.sqrt(2*nu)*distance/120.
    corr = np.ones_like(z)
    use = z > 0
    corr[use] = 2**(1-nu)/gamma(nu)*z[use]**nu*kv(nu,z[use])
    return corr


def independent_analysis(xy, values, shape):
    # Solve the augmented ordinary-kriging system using the archived lookup convention.
    grid = np.arange(0., 600.02, .02)
    lookup = covariance(grid)
    covariance_matrix = np.interp(cdist(xy,xy),grid,lookup)
    covariance_matrix += np.eye(len(xy))*(.7722155247954949+1e-8)
    augmented = np.block([[covariance_matrix,np.ones((len(xy),1))],
                          [np.ones((1,len(xy))),np.zeros((1,1))]])
    weights = np.linalg.solve(augmented,np.vstack([values,np.zeros((1,2))]))
    yy,xx = np.indices(shape)
    targets = np.column_stack([xx.ravel(),yy.ravel()])
    results = []
    for chunk in np.array_split(targets, 16):
        cross = np.interp(cdist(chunk,xy),grid,lookup)
        results.append(cross @ weights[:-1]+weights[-1])
    return np.vstack(results).T.reshape(2,*shape)


def main():
    d = json.loads(REPORT.read_text())
    cases = d['cases']
    assert len(cases) == len(set(c['case'] for c in cases)) == 96
    assert {c['environment'] for c in cases} == {0,2,4}
    assert all(not item['exclusions'] for item in d['inventory'])
    by_key = {c['case']:c for c in cases}
    for item in d['inventory']:
        case = by_key[item['case']]
        path = ROOT/(case['case']+'.npz')
        assert digest(path) == item['feature_sha256']
        with np.load(path) as z:
            assert str(z['source_hash']) == item['input_sha256']
            for name, fit in d['folds'][str(case['environment'])].items():
                expect = len(z['xy'])-int(len(z['xy'])*fit['reject'])
                assert expect == case['scores'][name]['retained']
            if case['block'] != 0:
                continue
            name = d['selected']
            fit = d['folds'][str(case['environment'])][name]
            features = z['x'][:,fit['columns']]
            features = np.where(np.isfinite(features), features, fit['median'])
            linear = ((features-fit['mean'])/fit['scale']) @ fit['coef'] + fit['intercept']
            order = sorted(range(len(linear)),key=lambda i:(-linear[i],i))
            keep = order[int(len(order)*fit['reject']):]
            xy,uv,rain = z['xy'],z['uv'],z['rain']
            reference = independent_analysis(xy,z['truth'],rain.shape)
            # Match the native conversion of float32 LK pixels to m/s at entry to kriging.
            velocity = uv[keep]*1000.*1./300.
            dense = independent_analysis(xy[keep],velocity,rain.shape)*.3
            wet = rain >= 1
            rmse = np.sqrt(np.square(dense[:,wet]-reference[:,wet]).sum(axis=0).mean())
            np.testing.assert_allclose(rmse,case['scores'][name]['rmse'],rtol=0,atol=1e-10)
    for name, metrics in d['equal_storm'].items():
        storm_values = []
        storm_csi = []
        for env in (0,2,4):
            subset = [r for r in cases if r['environment']==env]
            assert len(subset) == 32
            storm_values.append(np.mean([r['scores'][name]['rmse'] for r in subset]))
            csi = []
            for q in ('1','5'):
                values = [r['counts'][name][q] for r in subset]
                h,m,f = [sum(c[k] for c in values) for k in ('hits','misses','false_alarms')]
                csi.append(h/(h+m+f))
            storm_csi.append(csi)
        np.testing.assert_allclose(np.mean(storm_values),metrics['rmse'])
        np.testing.assert_allclose(np.mean(storm_csi,axis=0),[metrics['csi_1'],metrics['csi_5']])
    print('Verified 96 checkpoint hashes, retention counts, six method summaries and three independent kriging reconstructions.')


if __name__ == '__main__':
    main()
