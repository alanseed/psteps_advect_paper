"""Independent finite-grid spectral/covariance estimator contracts."""
import numpy as np
from numpy.testing import assert_allclose
from psteps_advect.validate_motion_generator import (
    geometry,ordinary_s2,periodic_s2,spectrum_statistics,clone_rng,
)
from psteps_advect.spatial_structure import EDGES


def test_replay_generator_does_not_consume_input_stream():
    source=np.random.default_rng(451)
    a=clone_rng(source).normal(size=12);b=clone_rng(source).normal(size=12)
    assert_allclose(a,b);assert_allclose(source.normal(size=12),a)


def test_ordinary_variogram_matches_direct_unordered_pairs():
    n=9;g=geometry(n);z=np.random.default_rng(772).normal(size=(n,n));z=(z-z.mean())/z.std()
    yy,xx=np.indices((n,n));xy=np.column_stack([xx.ravel(),yy.ravel()]);i,j=np.triu_indices(n*n,1)
    d=np.linalg.norm(xy[i]-xy[j],axis=1);count=np.histogram(d,EDGES)[0]
    total=np.histogram(d,EDGES,weights=(z.ravel()[i]-z.ravel()[j])**2)[0]
    target=np.divide(total,count,out=np.full(len(count),np.nan),where=count>0)
    assert_allclose(ordinary_s2(z,g),target,atol=1e-12,equal_nan=True)


def test_periodic_covariance_matches_mean_over_all_translations():
    n=6;g=geometry(n);z=np.random.default_rng(91).normal(size=(n,n));z=(z-z.mean())/z.std()
    translated=np.array([ordinary_s2(np.roll(z,(i,j),axis=(0,1)),g) for i in range(n) for j in range(n)])
    assert_allclose(np.mean(translated,axis=0),periodic_s2(abs(np.fft.fft2(z))**2,g),atol=1e-12,equal_nan=True)


def test_spectral_estimator_recovers_exact_mode_power_law():
    n=250;g=geometry(n);beta=3.1;r=g['radius']
    noise=np.fft.fft2(np.random.default_rng(71).normal(size=(n,n)));phase=noise/abs(noise)
    amplitude=np.zeros_like(r);use=r>0;amplitude[use]=r[use]**(-beta/2)
    field=np.fft.ifft2(phase*amplitude).real;field=(field-field.mean())/field.std()
    _,_,estimate=spectrum_statistics(field,g)
    assert_allclose(estimate,beta,atol=1e-11)
