"""Bounded exponential and linear descriptions of central residual variograms."""
import numpy as np

LOG20=np.log(20.)
RANGES=np.arange(5.,100.0001,.5)


def exponential(h,intercept,partial_sill,range95):
    h=np.asarray(h,float)
    if intercept<0 or partial_sill<0 or range95<=0:raise ValueError('Invalid exponential parameters')
    return np.where(h==0,0.,intercept+partial_sill*(-np.expm1(-LOG20*h/range95)))


def positive_affine_profile(x,y):
    """Exact nonnegative two-column least squares for every basis and curve.

    x: G x N basis values; y: K x N responses. The optimum is the unconstrained
    solution if feasible, or one of the two nonnegative coefficient axes.
    Centred moments avoid subtracting nearly equal uncentred determinants.
    """
    x=np.atleast_2d(np.asarray(x,float));y=np.atleast_2d(np.asarray(y,float))
    if x.shape[1]!=y.shape[1] or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('Finite matching curves required')
    xm=x.mean(axis=1);ym=y.mean(axis=1);xc=x-xm[:,None];yc=y-ym[:,None]
    denominator=np.sum(xc*xc,axis=1)
    slope=np.divide(yc@xc.T,denominator[None],out=np.zeros((len(y),len(x))),where=denominator[None]>1e-28)
    intercept=ym[:,None]-slope*xm[None]
    slopes=[slope,np.zeros_like(slope),np.maximum((y@x.T)/np.sum(x*x,axis=1)[None],0)]
    intercepts=[intercept,np.maximum(ym[:,None],0)*np.ones_like(intercept),np.zeros_like(intercept)]
    candidates=[]
    for a,b in zip(intercepts,slopes):
        error=np.sum((y[:,None,:]-a[:,:,None]-b[:,:,None]*x[None])**2,axis=2)
        error[(a<0)|(b<0)]=np.inf;candidates.append(error)
    loss=np.stack(candidates,axis=-1);choice=np.argmin(loss,axis=-1)
    best=np.take_along_axis(loss,choice[...,None],axis=-1)[...,0]
    aa=np.take_along_axis(np.stack(intercepts,axis=-1),choice[...,None],axis=-1)[...,0]
    bb=np.take_along_axis(np.stack(slopes,axis=-1),choice[...,None],axis=-1)[...,0]
    return aa,bb,best


def fit_batch(h,y,ranges=RANGES):
    """Grid-profile fit; common finite bins are chosen by the caller."""
    h=np.asarray(h,float);y=np.atleast_2d(np.asarray(y,float));ranges=np.asarray(ranges,float)
    if len(h)<4 or (h<=0).any() or len(ranges)<2 or (ranges<=0).any():raise ValueError('Insufficient positive lags or ranges')
    basis=-np.expm1(-LOG20*h[None]/ranges[:,None])
    aa,bb,sse=positive_affine_profile(basis,y)
    ix=np.argmin(sse,axis=1);rows=np.arange(len(y))
    intercept=aa[rows,ix];partial=bb[rows,ix];range95=ranges[ix].copy();error=sse[rows,ix]
    # A constant curve has no structured sill; its range is undefined.
    flat=partial<=1e-8*np.maximum(np.abs(y).mean(axis=1),1e-12)
    range95[flat]=np.nan
    la,lb,le=positive_affine_profile(h[None],y)
    return dict(intercept=intercept,partial_sill=partial,sill=intercept+partial,range95=range95,scale_km=range95/LOG20,
        sse=error,profile_sse=sse,range_grid=ranges,at_upper_bound=(ix==len(ranges)-1)&~flat,at_lower_bound=(ix==0)&~flat,
        linear_intercept=la[:,0],linear_slope=lb[:,0],linear_sse=le[:,0])


def fit_curve(h,y,ranges=RANGES):
    h=np.asarray(h,float);y=np.asarray(y,float);valid=np.isfinite(h)&np.isfinite(y)
    if valid.sum()<4:return dict(supported=False,bins=int(valid.sum()))
    f=fit_batch(h[valid],y[valid],ranges)
    result={k:(v[0].item() if isinstance(v[0],np.generic) else v[0]) for k,v in f.items() if k not in ['profile_sse','range_grid']}
    result.update(supported=True,bins=int(valid.sum()),profile_sse=f['profile_sse'][0],range_grid=f['range_grid'])
    return result
