import numpy as np
import pytest
from psteps_advect.e5_censoring import score,pair_summary


def test_censor_largest_vector_norms_with_shared_uv_mask_and_energy():
    t=np.zeros((40,2));p=t.copy();y=np.ones((40,2))
    y[5]=[20,0];y[9]=[0,-30]
    result,keep=score(t,p,y)
    assert result['n_excluded']==2 and keep.sum()==38
    np.testing.assert_array_equal(np.flatnonzero(~keep),[5,9])
    np.testing.assert_allclose(result['censored95']['component_mse'],[1,1])
    assert result['censored95']['mse']==result['censored95']['rmse']==1
    np.testing.assert_allclose(result['ordinary']['component_mse'],np.mean(y*y,axis=0))
    np.testing.assert_allclose(result['removed_residual_energy_fraction'],1300/1376)
    assert result['raw_vector_residual_quantiles'][-1]==30


def test_exact_ties_retain_stable_original_order_and_no_component_selection():
    t=np.zeros((22,2));y=np.tile([1.,0.],(22,1))
    result,keep=score(t,t,y)
    np.testing.assert_array_equal(np.flatnonzero(keep),np.arange(20))
    assert result['n_excluded']==2
    assert result['censored95']['mse']==.5


def test_minimum_support_is_applied_after_censoring():
    t=np.zeros((21,2))
    result,keep=score(t,t,np.ones_like(t))
    assert result['ordinary']['status']=='scorable'
    assert result['censored95']['status']=='insufficient_support'
    assert result['censored95']['mse'] is None and keep.sum()==19


def test_zero_residual_energy_and_empty_population():
    t=np.zeros((40,2));result,_=score(t,t,t)
    assert result['removed_residual_energy_fraction']==0.
    assert result['censored95']['mse']==0.
    result,keep=score(t[:0],t[:0],t[:0])
    assert len(keep)==0 and result['n_excluded']==0
    assert result['ordinary']['mse'] is None


def test_nonfinite_values_are_not_silently_censored():
    t=np.zeros((40,2));y=t.copy();y[2,0]=np.nan
    with pytest.raises(ValueError,match='finite'):score(t,t,y)


def test_condition_rmse_is_sqrt_averaged_mse_and_bootstrap_is_paired():
    rows=[dict(transport={'censored95':{'mse':a}},evolving={'censored95':{'mse':b}})
          for a,b in [(1.,4.),(9.,16.)]]
    draws=np.array([[0,1],[0,0],[1,1]])
    result,(a,b)=pair_summary(rows,draws,'censored95')
    assert result['transport_mse']==5 and result['evolving_mse']==10
    np.testing.assert_allclose(result['delta_rmse'],np.sqrt(10)-np.sqrt(5))
    np.testing.assert_allclose(a,[5,1,9]);np.testing.assert_allclose(b,[10,4,16])
