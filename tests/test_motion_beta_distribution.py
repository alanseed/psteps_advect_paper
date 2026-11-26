import numpy as np

from psteps_advect.motion_beta_distribution import distribution, standard_spectra
from pysteps_param.rain_stats_compute import power_spectrum_1D


def test_constant_translation_has_no_beta():
    estimates = standard_spectra(np.full((2, 250, 250), 3.14))
    assert all(beta is None for beta, _ in estimates.values())


def test_native_api_identity_and_low_variance_rule():
    rng = np.random.default_rng(771)
    field = rng.normal(size=(2, 250, 250))
    field[1] *= .01
    actual = standard_spectra(field)
    _, expected = power_spectrum_1D(field[0])
    assert actual['native_signed_u'][0] == expected['beta_1']
    assert actual['native_positive_u'][0] == -expected['beta_1']
    assert actual['native_signed_v'][0] is None


def test_power_density_slope_convention_on_independent_fields():
    rng = np.random.default_rng(9862)
    f = np.fft.fftfreq(250)
    k = np.hypot(f[:, None], f[None, :])
    k[0, 0] = np.inf
    betas = []
    for _ in range(32):
        z = np.fft.ifft2(np.fft.fft2(rng.normal(size=(2, 250, 250))) * k**(-2.7/2)).real
        betas.append(standard_spectra(z)["native_positive_u"][0])
    # A shell-summed spectrum would instead give approximately beta minus one.
    assert abs(np.mean(betas) - 2.7) < .15


def test_equal_storm_weighting_and_missing():
    result = distribution([1, 1, 1, 5, None], ["a", "a", "a", "b", "b"])
    assert result["n"] == 4
    assert result["events"] == 2
    assert result["time_weighted"][3] == 2
    assert result["equal_storm"][3] == 5
