"""Weighting, exclusions and explicit histogram-quantile resolution."""
import numpy as np
import pytest
from scipy.special import ndtr
from psteps_advect.lk_marginals import (
    standardise,histogram_quantiles,aggregate,PIT_EDGES,Z_EDGES,
)


def test_normalisation_and_degenerate_components():
    x=np.array([-4.,1.,2.,7.])
    z,reason=standardise(x)
    assert reason is None
    assert np.mean(z)==pytest.approx(0,abs=1e-14)
    assert np.std(z,ddof=0)==pytest.approx(1)
    assert standardise([1])[1]=="too_few_vectors"
    assert standardise([3,3,3])[1]=="constant_component"
    with pytest.raises(ValueError):standardise([1,np.nan])


def test_equal_frame_weight_and_ratio_bootstrap():
    # Two fields in storm A, one in B. Each field contributes total mass one,
    # regardless of its vector count; resampling storms preserves frame weights.
    pit=np.zeros((2,len(PIT_EDGES)-1));pit[0,0]=2;pit[1,-1]=1
    z=np.zeros((2,len(Z_EDGES)-1));z[0,6000]=2;z[1,6800]=1
    result=aggregate(pit,z,np.array([2,1]),np.array([[1,1],[2,0],[0,2]],float))
    assert result["fields"]==3
    assert result["pit_density"][0]*.05==pytest.approx(2/3)
    assert result["pit_density"][-1]*.05==pytest.approx(1/3)
    assert np.dot(result["pit_density"],np.diff(PIT_EDGES))==pytest.approx(1)
    assert np.isfinite(result["qq_ci95"]).all()


def test_histogram_quantiles_and_no_tail_loss():
    rng=np.random.default_rng(10)
    x=rng.normal(size=50000)
    hist,_=np.histogram(x,Z_EDGES)
    q=np.array([.001,.01,.5,.99,.999])
    estimate=histogram_quantiles(hist,Z_EDGES,q)
    # Exact empirical inverse CDF, with ties/quantile interpolation explicit.
    exact=np.quantile(x,q,method="inverted_cdf")
    np.testing.assert_allclose(estimate,exact,atol=.005)
    extreme=np.array([-32.,0.,32.])
    assert np.histogram(extreme,Z_EDGES)[0].sum()==3
    assert np.histogram(ndtr(extreme),PIT_EDGES)[0].sum()==3


def test_weighting_not_vector_pooling():
    small=np.array([.1,.2]);large=np.full(100,.8)
    weighted=(np.histogram(small,PIT_EDGES)[0]/len(small)+
              np.histogram(large,PIT_EDGES)[0]/len(large))/2
    assert weighted[PIT_EDGES[:-1]>=.5].sum()==pytest.approx(.5)
    assert np.histogram(np.r_[small,large],PIT_EDGES)[0][PIT_EDGES[:-1]>=.5].sum()/102>.9


def test_density_coarsening_preserves_mass_and_frame_weighting():
    from psteps_advect.lk_density import density_statistics
    # Two fields in A, one in B; retain mass even outside the visible [-4,4].
    hist=np.zeros((2,12800));hist[0,6400]=2;hist[1,-1]=1
    result=density_statistics(hist,Z_EDGES,np.array([2,1]),
                              np.array([[1,1],[2,0],[0,2]],float))
    widths=np.diff(result['edges']);density=np.array(result['density'])
    assert np.dot(density,widths)==pytest.approx(1)
    assert density[-1]*widths[-1]==pytest.approx(1/3)
    assert density[320]*widths[320]==pytest.approx(2/3)
    assert np.array(result['ci95']).shape==(2,640)
    with pytest.raises(ValueError,match='mass'):
        density_statistics(hist,Z_EDGES,np.array([1,1]),np.ones((1,2)))
    with pytest.raises(ValueError,match='partition'):
        density_statistics(hist,Z_EDGES,np.array([2,1]),np.ones((1,2)),factor=3)
