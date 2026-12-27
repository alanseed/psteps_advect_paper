import numpy as np
from psteps_advect.central_residual_model import exponential,fit_curve


def test_custom_10_125_range_bounds_recover_above_previous_cap():
    h=np.array([22.5,27.5,32.5,37.5,42.5,47.5,55,65,75,85,95,106.25,118.75])
    y=exponential(h,.2,1.5,110)
    old=fit_curve(h,y);new=fit_curve(h,y,np.arange(10,125.01,.5))
    assert old['range95']==100 and old['at_upper_bound']
    assert new['range95']==110 and not new['at_upper_bound']
    np.testing.assert_allclose([new['intercept'],new['partial_sill']],[.2,1.5],atol=1e-11)


def test_custom_lower_bound_is_10km():
    h=np.array([5,7.5,10,15,20,30,40,60,80,100,120.])
    new=fit_curve(h,exponential(h,.1,1.5,5),np.arange(10,125.01,.5))
    assert new['range95']==10 and new['at_lower_bound']
