"""Converged finite-interval truth for the semilagrangian renderer."""
import numpy as np
from .synthetic_lk import forward_displacement,sample


def invert_transport(backward,xy,tolerance=1e-4,additional_iterations=2000):
    """Preserve converged legacy results; extend only slow fixed-point solves.

    Residuals are in pixels. Failure is explicit, never replaced by local
    prescribed velocity or a newly drawn realisation.
    """
    xy=np.asarray(xy,float)
    displacement,residual=forward_displacement(backward,xy,tolerance)
    bad=np.flatnonzero(residual>=tolerance);iterations=0
    if len(bad):
        destination=xy[bad]+displacement[bad]
        for iterations in range(additional_iterations+1):
            error=destination+sample(backward,destination)-xy[bad]
            if np.max(abs(error),initial=0)<tolerance:break
            if iterations==additional_iterations:raise ValueError('Transport inversion did not converge')
            destination-=.7*error
        displacement[bad]=destination-xy[bad]
        residual[bad]=np.max(abs(destination+sample(backward,destination)-xy[bad]),axis=1)
    return displacement,dict(points=len(xy),extended_points=len(bad),additional_iterations=iterations,
                             max_residual_pixels=float(residual.max(initial=0)))
