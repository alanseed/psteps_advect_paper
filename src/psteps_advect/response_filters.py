"""Engineering kernels for matched-support spatial-response calibration.

FFT multipliers act on amplitude, not power. The initial flexible model is
real, isotropic and nonnegative; a disk average can have negative side lobes.
"""
import warnings
import numpy as np
from scipy.optimize import least_squares
from .spatial_structure import EDGES

WAVELENGTHS = np.array([128., 64., 32., 16., 8., 4.])
FIT_BINS = (EDGES[:-1] >= 5) & (EDGES[1:] <= 100)


def frequencies(shape):
    return np.hypot(np.fft.fftfreq(shape[0])[:, None], np.fft.fftfreq(shape[1])[None, :])


def radial_basis(shape):
    """Piecewise-linear partition in log frequency; flat endpoint continuation."""
    radius = frequencies(shape)
    knots = np.log(1/WAVELENGTHS)
    x = np.log(np.maximum(radius, np.finfo(float).tiny))
    weights = np.stack([np.interp(x, knots, np.eye(len(knots))[i]) for i in range(len(knots))])
    # Centred fields have no DC. Preserve their separate mean in apply_filter.
    weights[:, 0, 0] = 0
    return weights


def gaussian_response(shape, sigma):
    return np.exp(-2*np.pi**2*sigma**2*frequencies(shape)**2)


def disk_response(shape, radius):
    """Exact discrete circular average on the periodic unit-km grid."""
    # These are integer lattice offsets. Floating FFT coordinates can put
    # boundary pixels just outside the disk (e.g. radius 15 on a 250 grid).
    yy = np.rint(np.fft.fftfreq(shape[0])*shape[0])
    xx = np.rint(np.fft.fftfreq(shape[1])*shape[1])
    kernel = (np.hypot(yy[:, None], xx[None, :]) <= radius).astype(float)
    kernel /= kernel.sum()
    return np.fft.fft2(kernel).real


def apply_filter(field, amplitude):
    field = np.asarray(field, float)
    mean = field.mean(axis=(-2, -1), keepdims=True)
    return mean + np.fft.ifft2(np.fft.fft2(field-mean)*amplitude).real


def basis_fields(field):
    field = np.asarray(field, float)
    transformed = np.fft.fft2(field-field.mean(axis=(-2, -1), keepdims=True))
    return np.fft.ifft2(transformed[:, None]*radial_basis(field.shape[-2:])[None]).real


def pair_indices(xy):
    i, j = np.triu_indices(len(xy), 1)
    distance = np.linalg.norm(xy[j]-xy[i], axis=1)
    bins = np.searchsorted(EDGES, distance, side='right')-1
    bins[distance == EDGES[-1]] = len(EDGES)-2
    good = (distance > 0) & (distance <= EDGES[-1])
    return i[good], j[good], bins[good]


def semivariance(values, geometry, minimum_pairs=30):
    """Ordinary physical increments; same pair geometry for every candidate."""
    values = np.asarray(values, float)
    i, j, bins = geometry
    count = np.bincount(bins, minlength=len(EDGES)-1)
    result = np.full((values.shape[1], len(count)), np.nan)
    if len(values) < 20:
        return result, count
    for c in range(values.shape[1]):
        sums = np.bincount(bins, weights=(values[j, c]-values[i, c])**2/2, minlength=len(count))
        np.divide(sums, count, out=result[c], where=count >= minimum_pairs)
    return result, count


def increment_gram(samples, geometry):
    """gamma_b(g) = g.T Q_b g; no FFT or interpolation of the LK observations."""
    i, j, bins = geometry
    count = np.bincount(bins, minlength=len(EDGES)-1)
    n, components, bands = samples.shape
    result = np.full((components, len(count), bands, bands), np.nan)
    if n < 20:
        return result, count
    increments = samples[j]-samples[i]
    for b in np.flatnonzero(count >= 30):
        selected = increments[bins == b]
        result[:, b] = np.einsum('nci,ncj->cij', selected, selected)/(2*count[b])
    return result, count


def predicted_gamma(gram, gains):
    return np.einsum('i,...ij,j->...', gains, gram, gains)


def median_conditions(values, labels):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.array([np.nanmedian(values[labels == b], axis=0) for b in np.unique(labels)])


def fit_response(gram, observed, labels, penalty=0., noise_variance=0., initial=None):
    """Equal beta/component/bin log-median discrepancies plus gain roughness.

    Noise variance is known only in artificial estimator controls. It is not
    a fitted/subtracted LK nugget. Support counts are reported by the caller.
    """
    target = median_conditions(observed, labels)[..., FIT_BINS]
    valid = np.isfinite(target) & (target > 0)
    if not valid.all():
        raise ValueError('Unresolved objective bins in engineering control')
    def residual(gains):
        curves = predicted_gamma(gram, gains) + noise_variance
        predicted = median_conditions(curves, labels)[..., FIT_BINS]
        data = (np.log(np.maximum(predicted, 1e-15))-np.log(target)).ravel()/np.sqrt(target.size)
        return np.r_[data, np.sqrt(penalty)*np.diff(gains, n=2)/2]
    fits = [least_squares(residual, np.full(gram.shape[-1], start) if initial is None else initial,
                          bounds=(0., 2.), max_nfev=300, ftol=1e-10, xtol=1e-10, gtol=1e-10)
            for start in ([.4, 1.] if initial is None else [1.])]
    best = min(fits, key=lambda r: np.sum(r.fun**2))
    # Data-only local Jacobian; penalty must not manufacture identifiability.
    point = best.x; step = 1e-5
    jacobian = np.column_stack([(residual(point+np.eye(len(point))[i]*step)[:target.size]
                                -residual(point-np.eye(len(point))[i]*step)[:target.size])/(2*step)
                               for i in range(len(point))])
    singular = np.linalg.svd(jacobian, compute_uv=False)
    return dict(gains=point, cost=float(np.sum(best.fun**2)), success=bool(best.success),
                data_log_rmse=float(np.linalg.norm(best.fun[:target.size])),
                evaluations=best.nfev, singular_values=singular,
                condition_number=float(singular[0]/singular[-1]) if singular[-1] > 0 else None,
                boundary=bool(np.any(point < 1e-4) or np.any(point > 2-1e-4)))


def curve_score(gram, observed, labels, gains, noise_variance=0.):
    target = median_conditions(observed, labels)[..., FIT_BINS]
    predicted = median_conditions(predicted_gamma(gram, gains)+noise_variance, labels)[..., FIT_BINS]
    return float(np.sqrt(np.mean((np.log(np.maximum(predicted, 1e-15))-np.log(target))**2)))
