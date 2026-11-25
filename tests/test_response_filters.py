"""Independent filter, sampling and inverse-engineering checks."""
import numpy as np
import pytest
from numpy.testing import assert_allclose
from psteps_advect.response_filters import (
    apply_filter,radial_basis,basis_fields,gaussian_response,disk_response,
    pair_indices,semivariance,increment_gram,predicted_gamma,fit_response,FIT_BINS,
)


def test_partition_identity_and_mean_without_variance_renormalisation():
    rng=np.random.default_rng(17);field=rng.normal(size=(2,64,64))+np.array([4.,-3.])[:,None,None]
    assert_allclose(apply_filter(field,np.ones((64,64))),field,atol=3e-15)
    assert_allclose(basis_fields(field).sum(1)+field.mean((1,2))[:,None,None],field,atol=3e-15)
    filtered=apply_filter(field,gaussian_response((64,64),4))
    assert_allclose(filtered.mean((1,2)),field.mean((1,2)),atol=1e-14)
    assert np.all(filtered.std((1,2))<field.std((1,2))*.2)


def test_gaussian_attenuates_amplitude_and_power_by_different_factors():
    x=np.arange(64);field=np.cos(2*np.pi*4*x/64)[None,:]+np.zeros((64,1))
    response=gaussian_response((64,64),2.)
    filtered=apply_filter(field,response);gain=np.exp(-2*np.pi**2*2**2*(4/64)**2)
    assert_allclose(filtered,gain*field,atol=2e-15)
    assert_allclose(filtered.var()/field.var(),gain**2)


def test_disk_keeps_negative_spectral_lobes_and_preserves_dc():
    response=disk_response((64,64),8.)
    assert_allclose(response[0,0],1.)
    assert response.min()<-.05


def test_quadratic_variogram_matches_independent_enumeration():
    rng=np.random.default_rng(91);xy=rng.uniform(0,180,(90,2));samples=rng.normal(size=(90,2,6));gains=rng.uniform(.1,1,6)
    geometry=pair_indices(xy);q,counts=increment_gram(samples,geometry)
    direct,other=semivariance(samples@gains,geometry)
    assert_allclose(predicted_gamma(q,gains),direct,atol=1e-14,equal_nan=True)
    assert_allclose(counts,other)
    # Explicit list of unordered pairs, independently of the production geometry.
    from psteps_advect.spatial_structure import EDGES
    values=samples@gains
    for b in range(len(EDGES)-1):
        pairs=[(i,j) for i in range(90) for j in range(i+1,90)
               if EDGES[b]<=np.linalg.norm(xy[i]-xy[j])<EDGES[b+1]]
        if len(pairs)<30:continue
        measured=np.mean([(values[i]-values[j])**2/2 for i,j in pairs],axis=0)
        assert_allclose(direct[:,b],measured,atol=1e-14)


def test_too_few_vectors_remain_missing():
    xy=np.column_stack([np.arange(10)*6,np.zeros(10)]);geometry=pair_indices(xy)
    assert np.isnan(semivariance(np.ones((10,2)),geometry)[0]).all()
    assert np.isnan(increment_gram(np.ones((10,2,6)),geometry)[0]).all()


def test_exact_band_response_recovered_without_noise_or_penalty():
    # Positive definite per-bin quadratic forms give a solver control independent
    # of FFT construction and real LK sampling.
    rng=np.random.default_rng(118);a=rng.normal(size=(12,2,17,8,6))
    q=np.einsum('...ki,...kj->...ij',a,a)
    truth=np.array([1.,.9,.7,.4,.15,.03]);target=predicted_gamma(q,truth)
    fit=fit_response(q,target,np.repeat([2.3,2.7,3.1],4),penalty=0.)
    assert fit['success']
    assert_allclose(fit['gains'],truth,atol=1e-5)
    assert fit['data_log_rmse']<1e-7


def test_unresolved_bin_is_not_dropped_from_inverse_objective():
    q=np.ones((2,2,17,6,6));target=np.ones((2,2,17));target[:,:,np.flatnonzero(FIT_BINS)[2]]=np.nan
    with pytest.raises(ValueError,match='Unresolved'):
        fit_response(q,target,np.array([2.3,2.3]))


def test_periodic_crop_filter_matches_larger_tiled_spatial_reference():
    from scipy.ndimage import gaussian_filter
    rng=np.random.default_rng(52);field=rng.normal(size=(2,64,64))
    larger=np.tile(field,(1,3,3))
    reference=gaussian_filter(larger,sigma=(0,3,3),mode='reflect',truncate=6)[:,64:128,64:128]
    assert_allclose(apply_filter(field,gaussian_response((64,64),3)),reference,atol=2e-9)
