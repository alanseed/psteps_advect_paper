"""Common-support moment calculation and paired simple-scaling diagnostics."""
import numpy as np
import pytest
from psteps_advect.lk_q_sweep import Q,increment_moments,simple_scaling_diagnostics


def test_moments_match_direct_samples_and_keep_zero_increments():
    x=np.r_[np.zeros(20),np.arange(1,21),[7.,9.]]
    bins=np.r_[np.zeros(40,dtype=int),[1,1]];counts=np.array([40,2,0])
    moments,share=increment_moments(x,bins,counts)
    for qi,q in enumerate(Q):
        assert moments[qi,0]==pytest.approx(np.mean(x[:40]**q))
        assert share[qi,0]==pytest.approx(np.max(x[:40]**q)/np.sum(x[:40]**q))
    assert np.isnan(moments[:,1:]).all()
    np.testing.assert_array_equal(np.isfinite(moments),np.broadcast_to([True,False,False],moments.shape))
    with pytest.raises(ValueError):increment_moments([-1],[0],[1])


def test_q2_matches_classical_semivariance_with_standardisation():
    values=np.array([-2.,0.,1.,4.,7.,9.,10.,12.,15.])
    i,j=np.triu_indices(len(values),1)
    delta=abs(values[j]-values[i])/values.std(ddof=0)
    moments,_=increment_moments(delta,np.zeros(len(delta),int),np.array([len(delta)]))
    expected=np.mean(delta**2)/2
    assert moments[2,0]==pytest.approx(2*expected)


def test_simple_scaling_and_known_curvature_recovered():
    expected=.28*Q
    result=simple_scaling_diagnostics(expected)
    np.testing.assert_allclose(result['q2_line_residual'],0,atol=1e-15)
    assert result['primary']['H_origin_fit']==pytest.approx(.28)
    assert result['full']['quadratic_curvature']==pytest.approx(0,abs=1e-15)
    curved=.3*Q-.025*Q*(Q-2)
    result=simple_scaling_diagnostics(np.stack([expected,curved]))
    np.testing.assert_allclose(result['primary']['quadratic_curvature'],[0,-.025],atol=1e-14)
    np.testing.assert_allclose(result['full']['quadratic_H'],[.28,.3],atol=1e-14)
    assert result['q2_line_residual'][1,-1]<0


def test_gaussian_power_law_increment_moments_recover_common_H():
    from scipy.special import gamma
    from psteps_advect.lk_scaling import distance_matrix,fit_power
    from psteps_advect.spatial_structure import FINE_MID
    matrix=distance_matrix(1+.7*np.cos(FINE_MID/3)**2)
    H=.27
    fitted=[]
    # Exact absolute moments of Gaussian increments with std=(h/30)^H.
    for q in Q:
        gaussian_moment=2**(q/2)*gamma((q+1)/2)/np.sqrt(np.pi)
        curve=gaussian_moment*(matrix@(FINE_MID/30)**(q*H))
        fitted.append(fit_power(curve,matrix,(30,100))['exponent'])
    np.testing.assert_allclose(fitted,Q*H,atol=1e-6)
    result=simple_scaling_diagnostics(np.array(fitted))
    assert result['primary']['H_origin_fit']==pytest.approx(H,abs=1e-6)
    assert result['full']['quadratic_curvature']==pytest.approx(0,abs=1e-6)
