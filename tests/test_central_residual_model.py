import numpy as np
from scipy.optimize import nnls
from psteps_advect.central_residual_model import exponential,fit_curve,positive_affine_profile

H=np.array([22.5,27.5,32.5,37.5,42.5,47.5,55.,65.,75.,85.,95.])


def test_recover_known_range_and_practical_range_definition():
    f=fit_curve(H,exponential(H,.2,1.5,60.))
    assert f['range95']==60.
    np.testing.assert_allclose([f['intercept'],f['partial_sill']],[.2,1.5],atol=1e-12)
    np.testing.assert_allclose(exponential([0,60],.2,1.5,60),[0,.2+.95*1.5])


def test_range_cap_is_reported_instead_of_claiming_true_range():
    f=fit_curve(H,exponential(H,.2,1.5,200.))
    assert f['at_upper_bound'] and f['range95']==100 and f['sse']>0


def test_flat_curve_has_no_identifiable_range():
    f=fit_curve(H,np.ones_like(H))
    assert np.isnan(f['range95'])
    np.testing.assert_allclose(f['intercept'],1,atol=1e-10)


def test_nonnegative_solver_matches_independent_nnls():
    rng=np.random.default_rng(2723);x=np.array([H,-np.expm1(-np.log(20)*H/55)])
    y=np.stack([rng.uniform(0,2,len(H)),H*.01-.2,np.ones(len(H))])
    a,b,loss=positive_affine_profile(x,y)
    for i,response in enumerate(y):
        for j,basis in enumerate(x):
            coef,error=nnls(np.column_stack([np.ones(len(H)),basis]),response)
            np.testing.assert_allclose([a[i,j],b[i,j]],coef,atol=1e-10)
            np.testing.assert_allclose(loss[i,j],error**2,atol=1e-12)


def test_stationary_candidate_covariance_is_positive_definite():
    xy=np.random.default_rng(2711).normal(size=(50,2))*40
    d=np.linalg.norm(xy[:,None]-xy[None],axis=2)
    covariance=1.5*np.exp(-np.log(20)*d/60)+np.eye(len(d))*.2
    assert np.linalg.eigvalsh(covariance).min()>0
