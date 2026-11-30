"""Advection-only +60 minute forecast with frozen or background-transported residual."""
import numpy as np
from scipy.ndimage import map_coordinates
from .hierarchical_tracking import lattice,pullback


def inside(xy,shape):
    return (np.isfinite(xy).all(axis=0)&(xy[0]>=0)&(xy[0]<=shape[1]-1)&(xy[1]>=0)&(xy[1]<=shape[0]-1))


def integrate_backward(velocity_pixels_per_second,start,lead_seconds=3600,step_seconds=60):
    """Explicit midpoint, checking every velocity query and trajectory endpoint.

    Internally nearest-edge values keep coordinates finite after domain exit;
    an invalid path never becomes valid again and never yields a valid forecast.
    """
    velocity=np.asarray(velocity_pixels_per_second,float)
    if velocity.ndim!=3 or velocity.shape[0]!=2 or not np.isfinite(velocity).all():
        raise ValueError('Finite two-component velocity grid required')
    if lead_seconds<=0 or step_seconds<=0 or lead_seconds%step_seconds:
        raise ValueError('Positive lead divisible by integration step required')
    position=np.asarray(start,float).copy();shape=velocity.shape[1:]
    valid=inside(position,shape)
    def sample(xy):
        return np.stack([map_coordinates(v,xy[::-1],order=1,mode='nearest',prefilter=False) for v in velocity])
    current=sample(position)
    for _ in range(int(lead_seconds/step_seconds)):
        midpoint=position-.5*step_seconds*current
        valid &= inside(midpoint,shape)
        increment=sample(midpoint)
        position -= step_seconds*increment
        valid &= inside(position,shape)
        current=sample(position)
    return position,valid


def forecast(rain,residual_m_s,background_m_s,pixel_metres=1000,lead_seconds=3600,step_seconds=60):
    rain=np.asarray(rain,float);w=np.asarray(residual_m_s,float)/pixel_metres
    g=np.asarray(background_m_s,float)/pixel_metres
    if g.shape!=(2,) or not np.isfinite(g).all() or w.shape!=(2,*rain.shape) or pixel_metres<=0:
        raise ValueError('Incompatible rainfall, residual, background or spacing')
    grid=lattice(rain.shape)
    global_source=grid-g[:,None,None]*lead_seconds
    frozen_source,frozen_valid=integrate_backward(w+g[:,None,None],grid,lead_seconds,step_seconds)
    moving_source,moving_valid=integrate_backward(w,global_source,lead_seconds,step_seconds)
    sources=np.stack([global_source,frozen_source,moving_source])
    valid=np.stack([inside(global_source,rain.shape),frozen_valid,moving_valid])
    predictions=np.stack([pullback(rain,p) for p in sources])
    valid &= np.isfinite(predictions)
    predictions[~valid]=np.nan
    return dict(forecasts=predictions,departure_coordinates=sources,valid=valid)


def spatial_correlation(forecast,observed,mask):
    good=np.asarray(mask,bool)&np.isfinite(forecast)&np.isfinite(observed)
    n=int(good.sum())
    if n<2:return dict(correlation=None,n=n,reason='fewer_than_two_common_pixels')
    x=np.asarray(forecast,float)[good];y=np.asarray(observed,float)[good]
    x=x-x.mean();y=y-y.mean();xx=np.dot(x,x);yy=np.dot(y,y)
    if xx<=0 or yy<=0:return dict(correlation=None,n=n,reason='zero_forecast_or_observation_variance')
    return dict(correlation=float(np.clip(np.dot(x,y)/np.sqrt(xx*yy),-1,1)),n=n,reason=None)
