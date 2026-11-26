"""Nonwrapping E2 transport truth, finite Gaussian kernels and signed budgets."""
import numpy as np
from scipy.ndimage import correlate1d, map_coordinates, minimum_filter
from scipy.signal import fftconvolve

from .response_filters import pair_indices, semivariance

WIDTHS = [4., 6., 8., 10., 12.]
METHODS = ['identity'] + [f'gaussian_{w:g}' for w in WIDTHS] + ['disk_15']
TRUNCATE = 4.


def sample(field, xy):
    """Bilinear pixel-centre sampling; outside and incomplete support stay NaN."""
    field = np.asarray(field, float)
    xy = np.asarray(xy, float)
    return np.column_stack([map_coordinates(z, [xy[:, 1], xy[:, 0]], order=1,
                           prefilter=False, mode='constant', cval=np.nan) for z in field])


def power_law_motion(beta, mean, sd, seed, shape=(250, 250)):
    """Validated direct-lattice, per-realisation sample-mean/SD convention."""
    rng = np.random.default_rng(seed)
    radius = np.hypot(np.fft.fftfreq(shape[0])[:, None], np.fft.fftfreq(shape[1])[None, :])
    amplitude = np.zeros(shape)
    positive = radius > 0
    amplitude[positive] = radius[positive]**(-beta/2)
    fields = []
    for m, s in zip(mean, sd):
        z = np.fft.ifft2(np.fft.fft2(rng.standard_normal(shape))*amplitude).real
        z -= z.mean()
        fields.append(z*(s/z.std())+m)
    return np.array(fields)


def invert_map(backward, xy, tolerance=1e-4):
    """Bounded inversion of destination + backward(destination) = source.

    Stop a trajectory as unavailable as soon as its iterate leaves the map;
    no nearest-edge extension supplies truth. Preserve the first 100 relaxed
    fixed-point updates and allow at most 2000 extra updates only where needed.
    Nonconverged interior trajectories are explicitly numerical failures.
    """
    xy = np.asarray(xy, float)
    destination = xy - sample(backward, xy)
    residual = np.full(len(xy), np.nan)
    iterations = np.zeros(len(xy), int)
    outside = np.zeros(len(xy), bool)
    converged = np.zeros(len(xy), bool)
    ny, nx = backward.shape[1:]
    for step in range(2101):
        active = ~outside & ~converged
        invalid = active & (~np.isfinite(destination).all(axis=1) |
                  (destination[:, 0] < 0) | (destination[:, 0] > nx-1) |
                  (destination[:, 1] < 0) | (destination[:, 1] > ny-1))
        outside |= invalid
        ix = np.flatnonzero(~outside & ~converged)
        if not len(ix):
            break
        error = destination[ix] + sample(backward, destination[ix]) - xy[ix]
        residual[ix] = abs(error).max(axis=1)
        converged[ix[residual[ix] < tolerance]] = True
        update = ~converged[ix]
        if step < 2100:
            destination[ix[update]] -= .7*error[update]
            iterations[ix[update]] += 1
    displacement = destination - xy
    displacement[~converged] = np.nan
    return displacement, dict(converged=converged, outside=outside,
                              failed=~outside & ~converged, residual=residual, iterations=iterations)


def gaussian_kernel(sigma):
    radius = int(TRUNCATE*sigma+.5)
    x = np.arange(-radius, radius+1)
    weights = np.exp(-.5*(x/sigma)**2)
    return weights/weights.sum()


def smooth(field, width, kind='gaussian'):
    """Normalized finite kernels, complete input support only; never renormalize NaNs."""
    field = np.asarray(field, float)
    valid = np.isfinite(field).all(axis=0)
    values = np.where(valid[None], field, 0.)
    if kind == 'identity':
        return field.copy(), valid
    if kind == 'gaussian':
        kernel = gaussian_kernel(width)
        radius = len(kernel)//2
        out = correlate1d(correlate1d(values, kernel, axis=1, mode='constant', cval=0.),
                          kernel, axis=2, mode='constant', cval=0.)
        complete = minimum_filter(valid.astype('u1'), size=2*radius+1, mode='constant', cval=0).astype(bool)
    elif kind == 'disk':
        radius = int(width)
        y, x = np.mgrid[-radius:radius+1, -radius:radius+1]
        footprint = np.hypot(x, y) <= width
        kernel = footprint/footprint.sum()
        out = np.array([fftconvolve(z, kernel, mode='same') for z in values])
        complete = minimum_filter(valid.astype('u1'), footprint=footprint, mode='constant', cval=0).astype(bool)
    else:
        raise ValueError(kind)
    out[:, ~complete] = np.nan
    return out, complete


def predictions(truth, xy):
    fields = [truth] + [smooth(truth, w)[0] for w in WIDTHS] + [smooth(truth, 15, 'disk')[0]]
    return np.stack([sample(z, xy) for z in fields])


def paired_budget(truth, prediction, observed):
    """Raw physical second moments, biases and centred covariance; exact cross term."""
    t, p, y = [np.asarray(a, float) for a in (truth, prediction, observed)]
    d, r, e = p-t, y-p, y-t
    result = dict(mse_e=np.mean(e*e, axis=0), mse_d=np.mean(d*d, axis=0),
        mse_r=np.mean(r*r, axis=0), cross_dr=2*np.mean(d*r, axis=0),
        bias_e=e.mean(axis=0), bias_d=d.mean(axis=0), bias_r=r.mean(axis=0),
        cov_dr=np.mean((d-d.mean(axis=0))*(r-r.mean(axis=0)), axis=0),
        cov_rt=np.mean((r-r.mean(axis=0))*(t-t.mean(axis=0)), axis=0),
        cov_rp=np.mean((r-r.mean(axis=0))*(p-p.mean(axis=0)), axis=0),
        residual_uv_cov=float(np.mean((r[:,0]-r[:,0].mean())*(r[:,1]-r[:,1].mean()))),
        residual_mad=1.4826*np.median(abs(r-np.median(r, axis=0)), axis=0),
        absolute_error_quantiles=np.quantile(abs(e), [.5,.9,.95,.99,1.], axis=0),
        absolute_residual_quantiles=np.quantile(abs(r), [.5,.9,.95,.99,1.], axis=0),
        vector_error_quantiles=np.quantile(np.linalg.norm(e, axis=1), [.5,.9,.95,.99,1.]))
    closure = abs(result['mse_e']-result['mse_d']-result['mse_r']-result['cross_dr'])
    if np.any(closure > 1e-10*np.maximum(1., result['mse_e'])):
        raise ValueError('Signed MSE budget does not close')
    result['closure_error'] = closure
    return result


def variogram_budget(xy, truth, prediction, observed):
    geometry = pair_indices(xy)
    t, p, y = [np.asarray(a, float) for a in (truth, prediction, observed)]
    d, r, e = p-t, y-p, y-t
    arrays = {}
    for name, value in [('t',t), ('p',p), ('y',y), ('d',d), ('r',r), ('e',e)]:
        arrays[name], count = semivariance(value, geometry)
    i, j, bins = geometry
    def cross(a, b):
        increment = (a[j]-a[i])*(b[j]-b[i])
        out = np.full_like(arrays['e'], np.nan)
        if len(xy) >= 20:
            for c in range(2):
                sums = np.bincount(bins, weights=increment[:,c], minlength=len(count))
                np.divide(sums, count, out=out[c], where=count >= 30)
        return out
    arrays['dr'] = cross(d, r)
    arrays['pr'] = cross(p, r)
    for lhs, a, b, c in [('e','d','r','dr'), ('y','p','r','pr')]:
        error = abs(arrays[lhs]-arrays[a]-arrays[b]-arrays[c])
        if np.any(error > 1e-10*np.maximum(1., arrays[lhs])):
            raise ValueError('Signed variogram budget does not close')
    return arrays, count
