"""Independent small-domain checks for the all-pairs Stage A calculation."""
import numpy as np
from scipy.spatial.distance import pdist
from psteps_advect.filter_distortion import full_geometry, full_semivariance, moments


def test_full_grid_variogram_matches_explicit_ordinary_pairs():
    rng=np.random.default_rng(41)
    field=rng.normal(size=(2,6,7))+100
    yy,xx=np.indices((6,7));xy=np.column_stack([xx.ravel(),yy.ravel()])
    distances=pdist(xy);edges=np.array([0.,1.5,3.,5.,8.])
    counts=np.histogram(distances,bins=edges)[0]
    expected=np.array([np.histogram(distances,bins=edges,weights=pdist(a.reshape(-1,1))**2/2)[0]/counts for a in field])
    geometry=full_geometry((6,7),edges)
    np.testing.assert_allclose(geometry[-1]/2,counts)
    np.testing.assert_allclose(full_semivariance(field,geometry),expected,rtol=1e-12,atol=1e-12)


def test_distortion_variance_identity_includes_signed_covariance_and_bias():
    truth=np.array([[1.,2.,3.,6.]])
    filtered=.4*truth+2
    a=moments(truth,filtered)[0]
    np.testing.assert_allclose(a[1],a[0]+a[2]+2*a[5])
    np.testing.assert_allclose(a[3],a[2]+a[4]**2)
    assert a[5]<0
