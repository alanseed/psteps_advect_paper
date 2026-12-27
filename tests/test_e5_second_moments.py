import numpy as np
import pytest

from psteps_advect.e5_second_moments import normalized_budget


def test_signed_budget_keeps_full_grid_denominator_on_selected_support():
    # A retained population with anti-correlated distortion and residual.
    # Variances are supplied from the whole truth grid, not the feature subset.
    truth = np.array([[0., 2.], [2., 0.], [8., 4.]])
    distortion = np.array([[1., 2.], [2., -1.], [3., 1.]])
    residual = -distortion / 2
    physical, normalized = normalized_budget(truth, truth+distortion,
                                             truth+distortion+residual, [4., 16.])
    np.testing.assert_allclose(physical[0], physical[1:].sum(axis=0))
    assert (physical[3] < 0).all()
    np.testing.assert_allclose(normalized, physical/[4., 16.])
    _, retained = normalized_budget(truth[:2], (truth+distortion)[:2],
                                    (truth+distortion+residual)[:2], [4., 16.])
    np.testing.assert_allclose(retained[1], np.mean(distortion[:2]**2, axis=0)/[4., 16.])


@pytest.mark.parametrize('variance', [[0., 1.], [-1., 1.], [np.nan, 1.], [1.]])
def test_normalization_rejects_undefined_truth_variance(variance):
    field = np.ones((4, 2))
    with pytest.raises(ValueError, match='positive full-grid'):
        normalized_budget(field, field, field, variance)
