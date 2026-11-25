"""Spatial units, irregular pair geometry, missing bins and model recovery."""
import numpy as np
import pytest
from scipy.spatial.distance import pdist
from psteps_advect.spatial_structure import (
    EDGES, FINE_MID, FINE_BIN, pair_geometry, field_variograms,
    matern_correlation, model_gamma, bin_predictions, fit_model,
)
from psteps_advect.lk_variograms import storm_totals, clean


def test_geometry_and_component_increments_against_direct_pair_loop():
    rng=np.random.default_rng(53)
    xy=rng.uniform(0,100,(35,2));v=np.column_stack((xy[:,0]/10,xy[:,1]/5))
    distance,angle=pair_geometry(xy)
    np.testing.assert_allclose(distance,pdist(xy))
    assert np.all((angle>=0)&(angle<180))
    stats,count,w=field_variograms(xy,v)
    for c in range(2):
        for b,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
            increments=[(v[i,c]-v[j,c])**2/2 for i in range(len(xy)) for j in range(i+1,len(xy))
                        if lo<=np.linalg.norm(xy[i]-xy[j])<hi]
            assert count[c,0,b]==len(increments)
            if len(increments)>=30:
                assert stats['raw'][c,0,b]==pytest.approx(np.mean(increments))
                assert stats['standardised'][c,0,b]==pytest.approx(np.mean(increments)/v[:,c].var())
                assert w[c,0,FINE_BIN==b].sum()==pytest.approx(1)
            else:
                assert np.isnan(stats['raw'][c,0,b])
                assert w[c,0,FINE_BIN==b].sum()==0


def test_exclusions_and_directions():
    xy=np.column_stack((np.arange(30)*3,np.zeros(30)))
    v=np.column_stack((np.arange(30),np.ones(30)))
    stats,count,w=field_variograms(xy,v)
    assert np.isfinite(stats['raw'][0,1]).any()  # all pairs along grid x
    assert np.isnan(stats['raw'][0,3]).all()  # no grid-y pairs
    assert np.isnan(stats['standardised'][1]).all()  # constant component
    assert count[1].sum()==0
    small,_,_=field_variograms(xy[:19],v[:19])
    assert np.isnan(small['raw']).all()
    with pytest.raises(ValueError):field_variograms(xy,v*np.nan)


def test_matern_convention_and_exponential_parameter_recovery():
    h=np.array([0.,1.,10.,100.])
    rho=35.
    np.testing.assert_allclose(matern_correlation(h,.5,rho),np.exp(-h/rho),rtol=1e-12)
    p=[.15,.8,rho,.5]
    np.testing.assert_allclose(model_gamma(h,p),np.where(h==0,0,.15+.8*(1-np.exp(-h/rho))))
    w=np.ones(len(FINE_MID))
    y=bin_predictions(p,w)
    fit=fit_model(y,w,'exponential')
    assert fit['status']=='ok'
    np.testing.assert_allclose(fit['parameters'],p,rtol=1e-4)
    assert fit['rmse']<1e-7


def test_cluster_sums_preserve_missing_and_equal_time_ratio():
    # Storm A has two times, B one. Unsupported bins remain missing.
    values=np.array([[1.,np.nan],[3.,np.nan],[8.,np.nan]])
    sums,counts=storm_totals(values,np.array([0,0,1]),2)
    np.testing.assert_allclose(sums[:,0],[4,8])
    np.testing.assert_allclose(counts[:,0],[2,1])
    assert sums[:,0].sum()/counts[:,0].sum()==4
    assert clean(np.array([np.nan,np.inf,1.]))==[None,None,1.]


def test_physical_variance_scale_does_not_hit_dimensionless_bounds():
    p=[12.,80.,35.,.5]
    w=np.ones(len(FINE_MID))
    y=bin_predictions(p,w)
    fit=fit_model(y,w,'exponential',amplitude_scale=100.)
    assert fit['status']=='ok'
    np.testing.assert_allclose(fit['parameters'],p,rtol=1e-4)
    assert fit['rmse']<1e-6
