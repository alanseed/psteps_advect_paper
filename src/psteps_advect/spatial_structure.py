"""Irregular-sample semivariograms and explicitly parameterised Matérn models."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import gammaln, kve
from scipy.spatial.distance import pdist

EDGES = np.r_[np.arange(0, 55, 5), np.arange(60, 101, 10), 112.5, 125.]
DIRECTIONS = ("omnidirectional", "grid_x", "45_deg", "grid_y", "135_deg")
FINE_EDGES = np.arange(0, 125.5, .5)
FINE_MID = (FINE_EDGES[1:] + FINE_EDGES[:-1]) / 2
FINE_BIN = np.searchsorted(EDGES, FINE_MID, side="right") - 1
MIN_PAIRS = 30
MIN_VECTORS = 20


def pair_geometry(xy_km):
    """Pair order agrees with scipy.pdist; angles modulo 180 from grid x."""
    xy = np.asarray(xy_km, float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
        raise ValueError("Finite two-dimensional projected coordinates required")
    i, j = np.triu_indices(len(xy), 1)
    delta = xy[j] - xy[i]
    distance = np.hypot(delta[:, 0], delta[:, 1])
    angle = np.degrees(np.arctan2(delta[:, 1], delta[:, 0])) % 180
    return distance, angle


def field_variograms(xy_km, velocity):
    """Each eligible bin has one field's mean squared increment / 2.

    Geometry is conditioned on LK feature sampling; this does not estimate a
    uniformly area-sampled covariance. Missing bins remain NaN, never zero.
    Return fine-distance weights summing to one in each eligible coarse bin,
    for model evaluation averaged over the same observed separations.
    """
    xy, velocity = np.asarray(xy_km), np.asarray(velocity, float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
        raise ValueError("Finite two-dimensional projected coordinates required")
    if velocity.shape != (len(xy), 2) or not np.isfinite(velocity).all():
        raise ValueError("Finite co-located U,V observations required")
    shape = (2, len(DIRECTIONS), len(EDGES)-1)
    result = {k: np.full(shape, np.nan) for k in ("raw", "standardised", "robust")}
    counts = np.zeros(shape, dtype=np.int64)
    weights = np.zeros((2, len(DIRECTIONS), len(FINE_MID)))
    if len(xy) < MIN_VECTORS:
        return result, counts, weights
    distance, angle = pair_geometry(xy)
    # Last edges are right-inclusive, as in numpy.histogram.
    bins = np.minimum(np.searchsorted(EDGES, distance, side="right")-1, len(EDGES)-2)
    fine = np.minimum(np.searchsorted(FINE_EDGES, distance, side="right")-1, len(FINE_MID)-1)
    within = (distance > 0) & (distance <= EDGES[-1])
    for c in range(2):
        scale = velocity[:, c].std(ddof=0)
        if scale <= 0:
            continue
        delta = pdist(velocity[:, c, None])
        for d in range(len(DIRECTIONS)):
            selected = within.copy()
            if d:
                separation = abs((angle - (d-1)*45 + 90) % 180 - 90)
                selected &= separation < 22.5
            b = bins[selected]
            num = np.bincount(b, minlength=shape[-1])
            good = num >= MIN_PAIRS
            counts[c, d] = num
            square = np.bincount(b, weights=delta[selected]**2, minlength=shape[-1])
            root = np.bincount(b, weights=np.sqrt(delta[selected]/scale), minlength=shape[-1])
            mean_square = np.divide(square, num, out=np.zeros_like(square, dtype=float), where=num>0)
            result["raw"][c, d, good] = mean_square[good]/2
            result["standardised"][c, d, good] = mean_square[good]/(2*scale**2)
            # Cressie-Hawkins estimator: 2 gamma = mean(sqrt(abs(increment)))^4 / correction.
            correction = .457 + .494/num[good] + .045/num[good]**2
            result["robust"][c, d, good] = (root[good]/num[good])**4/(2*correction)
            fine_count = np.bincount(fine[selected], minlength=len(FINE_MID))
            denominator = num[FINE_BIN]
            weights[c, d] = np.divide(fine_count, denominator,
                out=np.zeros_like(fine_count, dtype=float), where=good[FINE_BIN])
    return result, counts, weights


def matern_correlation(h, nu, rho):
    """R(h)=2^(1-nu)/Gamma(nu) z^nu K_nu(z), z=sqrt(2nu) h/rho."""
    h = np.asarray(h, float)
    z = np.sqrt(2*nu)*h/rho
    value = np.ones_like(z)
    positive = z > 0
    zp = z[positive]
    value[positive] = np.exp((1-nu)*np.log(2)-gammaln(nu)
                             +nu*np.log(zp)+np.log(kve(nu,zp))-zp)
    return value


def model_gamma(h, parameters):
    nugget, structured, rho, nu = parameters
    h = np.asarray(h)
    return np.where(h == 0, 0., nugget+structured*(1-matern_correlation(h,nu,rho)))


def bin_predictions(parameters, distance_weights):
    """Average covariance over pair distances, respecting equal-field weights."""
    mass = np.bincount(FINE_BIN, weights=distance_weights, minlength=len(EDGES)-1)
    numerator = np.bincount(FINE_BIN, weights=distance_weights*model_gamma(FINE_MID,parameters),
                            minlength=len(EDGES)-1)
    return np.divide(numerator, mass, out=np.full_like(mass,np.nan), where=mass>0)


MODELS = {"matern": None, "previous_nu_0.23": .23, "exponential": .5, "pure_nugget": 0.}


def fit_model(y, distance_weights, name="matern", max_lag=100, starts=True, amplitude_scale=1.):
    """Descriptive fit, equal bin weights; independent-pair likelihood is not used."""
    if not np.isfinite(amplitude_scale) or amplitude_scale <= 0:
        raise ValueError("Positive amplitude scale required")
    y = np.asarray(y) / amplitude_scale
    mask = np.isfinite(y) & (EDGES[1:] <= max_lag) & (EDGES[:-1] >= 5)
    if mask.sum() < 5:
        return {"status": "insufficient_bins"}
    if name == "pure_nugget":
        value = float(y[mask].mean())
        return {"status":"ok", "parameters":[value*amplitude_scale,0.,120.,.5],
                "rmse":float(np.sqrt(np.mean((y[mask]-value)**2))*amplitude_scale), "boundary":False}
    fixed = MODELS[name]
    lower = np.array([1e-8,1e-5,1.,.05])
    upper = np.array([4.,10.,2000.,3.])
    def expand(logp):
        p = np.exp(logp)
        return p if fixed is None else np.r_[p,fixed]
    size = 4 if fixed is None else 3
    def residual(logp):
        return (bin_predictions(expand(logp),distance_weights)-y)[mask]
    solutions=[]
    for rho,nu in ([(25,.2),(120,.5),(500,1.5)] if starts else [(120,.3)]):
        initial = np.array([.05,.9,rho,nu])[:size]
        fitted = least_squares(residual,np.log(initial),bounds=(np.log(lower[:size]),np.log(upper[:size])),
                               max_nfev=250,ftol=1e-7,xtol=1e-7,gtol=1e-7)
        solutions.append(fitted)
    best=min(solutions,key=lambda f:np.sum(f.fun**2))
    parameters=expand(best.x)
    boundary=bool(np.any(best.x-np.log(lower[:size])<.02) or np.any(np.log(upper[:size])-best.x<.02))
    parameters[:2] *= amplitude_scale
    lower[:2] *= amplitude_scale
    upper[:2] *= amplitude_scale
    return {"status":"ok" if best.success else "not_converged", "parameters":parameters.tolist(),
            "rmse":float(np.sqrt(np.mean(best.fun**2))*amplitude_scale),"boundary":boundary,
            "bounds":{"lower":lower[:size].tolist(),"upper":upper[:size].tolist()}}


def ratio_curves(sums, counts):
    return np.divide(sums,counts,out=np.full_like(sums,np.nan,dtype=float),where=counts>0)
