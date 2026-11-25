import numpy as np
from psteps_advect.stage_c import gamma_ensemble
from psteps_advect.response_filters import pair_indices,semivariance


def test_ensemble_spatial_scores_match_scalar_ordinary_pair_estimator():
    rng=np.random.default_rng(2);xy=rng.uniform(0,100,(40,2));draws=rng.normal(size=(5,2,40));g=pair_indices(xy)
    expected=np.array([semivariance(a.T,g)[0] for a in draws])
    np.testing.assert_allclose(gamma_ensemble(draws,g),expected,equal_nan=True)
