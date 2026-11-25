import numpy as np
from psteps_advect.conditional_motion import prior_power,noise_power,draw_field,covariance_at,GaussianConditioner
from psteps_advect.response_filters import gaussian_response


def test_power_conventions_match_ensemble_variance():
    p=prior_power((16,16),2.7,2.)
    assert p[0,0]==0
    np.testing.assert_allclose(np.fft.ifft2(p).real[0,0],4.)
    q=noise_power((16,16),.4,.6,3.)
    np.testing.assert_allclose(np.fft.ifft2(q).real[0,0],.16)
    z=draw_field(p,np.random.default_rng(4),4000)
    np.testing.assert_allclose(z.mean((1,2)),0,atol=1e-15)
    assert abs(np.mean(z*z)-4)<.08
    assert z.std((1,2)).std()>.05  # No per-realisation variance forcing.


def test_matheron_dense_simulation_agrees_with_gaussian_conditional_moments():
    shape=(12,12);p=prior_power(shape,2.7,1.);h=gaussian_response(shape,1.5)
    xy=np.array([[1,1],[5,2],[9,3],[3,6],[7,8]])
    probes=np.array([[2,2],[5,5],[8,8],[10,1]])
    model=GaussianConditioner(p,h,np.eye(len(xy))*.1,xy,probes,mean=4.)
    observed=np.array([3.5,4.,4.5,3.8,4.2])
    draws=model.dense_draws(observed,np.random.default_rng(71),4000)[:,probes[:,1],probes[:,0]]
    np.testing.assert_allclose(draws.mean(0),model.posterior_mean(observed),atol=.05)
    np.testing.assert_allclose(np.cov(draws,rowvar=False,ddof=0),model.posterior_covariance,atol=.05)


def test_loo_score_excludes_the_target_observation():
    shape=(10,10);p=prior_power(shape,2.7,1);h=gaussian_response(shape,1.)
    xy=np.array([[1,1],[5,2],[9,3],[3,6]])
    model=GaussianConditioner(p,h,np.eye(4)*.2,xy,xy,mean=2.)
    observed=np.array([1.,2.,4.,2.5]);scores=model.loo_scores(observed)
    for i in range(4):
        other=np.arange(4)!=i;k=model.covariance
        weights=np.linalg.solve(k[np.ix_(other,other)],k[other,i])
        prediction=2+weights@(observed[other]-2)
        variance=k[i,i]-k[i,other]@weights
        np.testing.assert_allclose(scores[i],(observed[i]-prediction)/np.sqrt(variance))
