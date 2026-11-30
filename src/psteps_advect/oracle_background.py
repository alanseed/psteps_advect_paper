"""Experiment 3: hindsight analysed background, with Eulerian residual frozen."""
import numpy as np
from .residual_transport import integrate_backward,inside,spatial_correlation
from .hierarchical_tracking import lattice,pullback


def forecast(rain,residual_m_s,backgrounds_m_s,pixel_metres=1000,lead_seconds=3600,step_seconds=60):
    """Background row 0 is issue-time; rows 1..12 cover successive future bins."""
    rain=np.asarray(rain,float);w=np.asarray(residual_m_s,float)/pixel_metres
    backgrounds=np.asarray(backgrounds_m_s,float)/pixel_metres
    if (rain.ndim!=2 or w.shape!=(2,*rain.shape) or not np.isfinite(w).all() or
        backgrounds.shape!=(13,2) or not np.isfinite(backgrounds).all() or pixel_metres<=0):
        raise ValueError('Finite residual, issue background and 12 future interval backgrounds required')
    if lead_seconds!=3600 or step_seconds<=0 or 300%step_seconds:
        raise ValueError('This bounded experiment requires a 3600 s lead and steps dividing 300 s')
    grid=lattice(rain.shape);g0=backgrounds[0];future=backgrounds[1:]
    frozen_background_source=grid-g0[:,None,None]*lead_seconds
    frozen_source,frozen_valid=integrate_backward(w+g0[:,None,None],grid,lead_seconds,step_seconds)
    oracle_background_source=grid-future.sum(0)[:,None,None]*300
    oracle_source=grid.copy();oracle_valid=inside(oracle_source,rain.shape)
    for g in future[::-1]:
        oracle_source,segment_valid=integrate_backward(w+g[:,None,None],oracle_source,300,step_seconds)
        oracle_valid &= segment_valid
    sources=np.stack([frozen_background_source,frozen_source,oracle_background_source,oracle_source])
    valid=np.stack([inside(frozen_background_source,rain.shape),frozen_valid,
                    inside(oracle_background_source,rain.shape),oracle_valid])
    predictions=np.stack([pullback(rain,p) for p in sources]);valid &= np.isfinite(predictions)
    predictions[~valid]=np.nan
    return dict(forecasts=predictions,departure_coordinates=sources,valid=valid)
