import json
from pathlib import Path

import numpy as np
import pytest

from psteps_advect.e2_experiment import seeds, prepare
from psteps_advect.e2_numerics import invert_map, power_law_motion, paired_budget, variogram_budget, smooth
from psteps_advect.e2_analysis import calibrate, bootstrap_mean, grid_variogram
from psteps_advect.e2_sources import checksum
from psteps_advect.e2_verification import controls


def test_independent_numerical_controls():
    assert controls()['passed']


def test_nonuniform_map_uses_finite_interval_inverse():
    yy,xx=np.indices((40,40)); backward=np.stack([-.1*xx,np.zeros_like(xx)]).astype(float)
    xy=np.array([[10.,12.],[20.,21.],[39.,10.]])
    displacement,info=invert_map(backward,xy)
    np.testing.assert_allclose(displacement[:2,0],xy[:2,0]/9,atol=2e-4)
    # Local instantaneous displacement .1*x is not the finite-interval inverse.
    assert abs(displacement[1,0]-2)> .2
    assert info['outside'][2] and np.isnan(displacement[2]).all()


def test_no_renormalization_over_missing_truth():
    field=np.full((2,100,100),2.)
    field[:,50,50]=np.nan
    smoothed,valid=smooth(field,4.)
    assert not valid[50,50] and not valid[50,60]
    assert np.isnan(smoothed[:,50,60]).all()
    np.testing.assert_allclose(smoothed[:,valid],2.,atol=1e-12)


def test_block_pairing_and_motion_moments():
    a=seeds('pilot',0,0); b=seeds('development',0,0);c=seeds('transfer',0,0)
    assert a!=b and b!=c and a[0]!=a[1]
    first=power_law_motion(2.7,[2.,-1.],[3.,4.],a[1])
    second=power_law_motion(2.7,[2.,-1.],[6.,8.],a[1])
    np.testing.assert_allclose(first.mean(axis=(1,2)),[2.,-1.],atol=1e-12)
    np.testing.assert_allclose(first.std(axis=(1,2)),[3.,4.],atol=1e-12)
    np.testing.assert_allclose(second-np.array([2.,-1.])[:,None,None],2*(first-np.array([2.,-1.])[:,None,None]),atol=1e-12)


def test_signed_budget_keeps_correlated_cross_term():
    rng=np.random.default_rng(927)
    t=rng.normal(size=(50,2)); p=.7*t; y=p+.4*(p-t)
    b=paired_budget(t,p,y)
    assert np.all(b['cross_dr']>0)
    np.testing.assert_allclose(b['mse_e'],b['mse_d']+b['mse_r']+b['cross_dr'],atol=1e-12)
    xy=rng.uniform(10,200,(50,2)); curves,_=variogram_budget(xy,t,p,y)
    np.testing.assert_allclose(curves['e'],curves['d']+curves['r']+curves['dr'],atol=1e-12,equal_nan=True)


def test_known_gaussian_calibration_and_missing_bootstrap():
    rng=np.random.default_rng(251);rows=[]
    for e in [0,2,4]:
        for block in range(8):
            t=rng.normal(size=(30,2)); predictions=np.array([t*(1-.06*i) for i in range(8)])
            rows.append(dict(scorable=True,block=block,group=(e,2.7,.75),x=predictions,y=predictions[3],mean=np.zeros(2)))
    chosen,_=calibrate(rows)
    assert chosen['width']==8 and chosen['gain']==1 and chosen['unit_gain']
    result=bootstrap_mean([1.,np.nan,1.],rng)
    assert result['supported_members']==2 and result['mean']==1
    assert bootstrap_mean([np.nan],rng)['mean'] is None


def test_main_requires_explicit_invertibility_review(tmp_path):
    inventory=tmp_path/'inventory';inventory.mkdir()
    (inventory/'source_documents.bson').write_bytes(b'fake')
    doc={'source_documents_sha256':checksum(inventory/'source_documents.bson')}
    (inventory/'inventory.json').write_text(json.dumps(doc))
    pilot=tmp_path/'pilot';pilot.mkdir()
    (pilot/'pilot_report.json').write_text(json.dumps(dict(complete=True,numerical_checks_passed=True)))
    with pytest.raises(ValueError,match='main is blocked'):
        prepare(tmp_path/'main',inventory,'main',pilot)
    assert not (tmp_path/'main').exists()


def test_prepare_freezes_configured_ok_sd_levels(tmp_path, monkeypatch):
    inventory=tmp_path/'inventory';inventory.mkdir()
    (inventory/'source_documents.bson').write_bytes(b'fake')
    factors=[.7/1.1,1.,1.9/1.1]
    doc=dict(source_documents_sha256=checksum(inventory/'source_documents.bson'),
             environments=[],motion_amplitude_factors=factors)
    (inventory/'inventory.json').write_text(json.dumps(doc))
    monkeypatch.setattr('psteps_advect.e2_experiment.software',lambda:dict(sources={}))
    result=prepare(tmp_path/'pilot',inventory,'pilot')
    np.testing.assert_allclose(np.array(result['amplitudes'])*1.1,[.7,1.1,1.9])
    doc['motion_amplitude_factors']=[1.,1.001]
    (inventory/'inventory.json').write_text(json.dumps(doc))
    with pytest.raises(ValueError,match='distinct archive keys'):
        prepare(tmp_path/'invalid',inventory,'pilot')


def test_grid_variogram_matches_explicit_nonwrapping_pairs():
    from scipy.spatial.distance import pdist
    from psteps_advect.spatial_structure import EDGES
    rng=np.random.default_rng(26);field=rng.normal(size=(2,12,12));field[:,2,4]=np.nan
    curve,_=grid_variogram(field)
    yy,xx=np.indices((12,12));valid=np.isfinite(field).all(axis=0)
    xy=np.column_stack([xx[valid],yy[valid]]);distance=pdist(xy)
    count=np.histogram(distance,EDGES)[0]
    for c in range(2):
        sums=np.histogram(distance,EDGES,weights=pdist(field[c,valid,None])**2/2)[0]
        expected=np.divide(sums,count,out=np.full(len(count),np.nan),where=count>0)
        np.testing.assert_allclose(curve[c],expected,atol=1e-12,equal_nan=True)
