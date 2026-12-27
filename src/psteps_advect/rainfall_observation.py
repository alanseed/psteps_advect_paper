"""Nowcast-compatible observation of a continuous internal dBR state."""
import numpy as np
from pysteps_param.transformer import DBTransformer
from pysteps_param.generation_qa import output_error,MAXIMUM_RAIN_RATE
from pysteps_param.db.core.nc_utils import RAIN_SCALE_FACTOR,RAIN_FILL_VALUE
from pysteps_param.stochastic_generator import STOCHASTIC_EPS
from scipy.stats import norm


class ObservationQAError(ValueError):
    pass


def parameter_screen(parameters):
    keys=['mean_db','stdev_db','rain_fraction','beta_1','beta_2']
    try:finite=all(np.isfinite(parameters.get(k,np.nan)) for k in keys)
    except (TypeError,ValueError):finite=False
    if not finite:
        return dict(compatible=False,reason='nonfinite_parameter')
    if parameters['stdev_db']<=0 or not 0<parameters['rain_fraction']<1:
        return dict(compatible=False,reason='invalid_marginal_parameters')
    if not parameters['beta_2']<=parameters['beta_1']<0:
        return dict(compatible=False,reason='invalid_spectral_parameters')
    upper=float(norm.ppf(1-STOCHASTIC_EPS,loc=parameters['mean_db'],scale=parameters['stdev_db']))
    peak=float(10**(upper/10)) if upper<3000 else float('inf')
    return dict(compatible=bool(peak<=MAXIMUM_RAIN_RATE),reason='compatible' if peak<=MAXIMUM_RAIN_RATE else 'deterministic_upper_limit',
        upper_dbr=upper,upper_mm_h=peak,maximum_mm_h=MAXIMUM_RAIN_RATE,cdf_epsilon=STOCHASTIC_EPS)


def observe(field,available=None,threshold_mm_h=1.):
    """QA before packing; preserve declared unavailability, never feed back.

    With no explicit availability mask every generated pixel must be finite.
    Known transport inflow may instead be declared unavailable geometrically.
    """
    field=np.asarray(field,float)
    valid=np.ones(field.shape,bool) if available is None else np.asarray(available,bool)
    if valid.shape!=field.shape:raise ValueError('Availability shape mismatch')
    if not valid.any():raise ObservationQAError('no_available_pixels')
    if not np.isfinite(field[valid]).all():raise ObservationQAError('nonfinite_generated_values')
    transformer=DBTransformer(threshold=threshold_mm_h)
    with np.errstate(over='ignore',invalid='ignore'):
        rain=transformer.inverse_transform(field)
    reason=output_error(rain[valid])
    if reason:raise ObservationQAError(reason)
    codes=np.full(field.shape,RAIN_FILL_VALUE,dtype=np.int16)
    scaled=np.round(rain[valid]/RAIN_SCALE_FACTOR)
    if (scaled>np.iinfo(np.int16).max).any():raise ObservationQAError('packing_overflow')
    codes[valid]=scaled.astype(np.int16)
    decoded=np.full(field.shape,np.nan);decoded[valid]=codes[valid].astype(float)*RAIN_SCALE_FACTOR
    mapped=transformer.transform(decoded)
    rain=rain.copy();rain[~valid]=np.nan
    return dict(rain_before_packing=rain,rain_mm_h=decoded,dbr=mapped,codes=codes,available=valid.copy())


def attempts(builder,maximum=5):
    """Retry only generation QA; callers construct an entire paired block."""
    log=[]
    for attempt in range(maximum):
        try:
            result=builder(attempt)
            log.append(dict(attempt=attempt,status='accepted'))
            return result,log
        except ObservationQAError as exc:
            log.append(dict(attempt=attempt,status='rejected',reason=str(exc)))
    raise ObservationQAError(f'Exhausted {maximum} whole-block attempts: {log}')
