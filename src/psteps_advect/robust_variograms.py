"""Same-support ordinary and robust sparse residual semivariograms."""
import numpy as np
from scipy.special import ndtri
from .response_filters import pair_indices
from .spatial_structure import EDGES

METHODS=('ordinary','cressie_hawkins','median_increment','retained95')
MEDIAN_FACTOR=1/(2*ndtri(.75)**2)


def increment_estimators(increments):
    """Three Gaussian-calibrated summaries; only ordinary targets mean delta²/2.

    Rows are pair increments and columns are vector components. The CH finite
    sample convention includes 0.045/N². Median uses a zero-centred absolute
    increment, not a location-free MAD, and is independent of pair orientation.
    """
    x=np.asarray(increments,float)
    if x.ndim==1:x=x[:,None]
    if x.ndim!=2 or not len(x) or not np.isfinite(x).all():raise ValueError('Finite nonempty pair increments required')
    n=len(x);absolute=np.abs(x)
    return np.stack([np.mean(x*x,axis=0)/2,
        np.mean(np.sqrt(absolute),axis=0)**4/(2*(.457+.494/n+.045/n**2)),
        MEDIAN_FACTOR*np.median(absolute,axis=0)**2])


def field_variograms(xy,residual,minimum_vectors=20,minimum_pairs=30):
    """Use identical pairs for all primary estimates and tail-energy accounting.

    Retained95 alone changes support, matching the existing truth-residual-rank
    sensitivity. No field, vector or bin is selected using a robust estimate.
    """
    xy=np.asarray(xy,float);r=np.asarray(residual,float)
    if xy.ndim!=2 or xy.shape[1]!=2 or r.shape!=(len(xy),2):raise ValueError('Expected N x 2 coordinates and residuals')
    if not np.isfinite(xy).all() or not np.isfinite(r).all():raise ValueError('Only finite eligible observations allowed')
    i,j,b=pair_indices(xy);nb=len(EDGES)-1
    counts=np.bincount(b,minlength=nb)
    curves=np.full((4,2,nb),np.nan);energy=np.full((2,2,nb),np.nan);pair_fraction=np.full((2,nb),np.nan)
    retained_counts=np.zeros(nb,int);n=len(r)
    order=np.argsort(np.linalg.norm(r,axis=1),kind='stable')
    top_masks=[];removed=[]
    for fraction in [.01,.05]:
        k=int(np.ceil(n*fraction));mask=np.zeros(n,bool)
        if k:mask[order[n-k:]]=True
        top_masks.append(mask);removed.append(k)
    if n<minimum_vectors:return dict(curves=curves,pair_counts=counts,retained_pair_counts=retained_counts,tail_energy_fraction=energy,tail_pair_fraction=pair_fraction,n=n,removed_counts=np.array(removed))
    difference=r[j]-r[i]
    retained=~top_masks[1];keep_pair=retained[i]&retained[j]
    retained_counts=np.bincount(b[keep_pair],minlength=nb)
    for k in range(nb):
        use=b==k
        if counts[k]<minimum_pairs:continue
        delta=difference[use];curves[:3,:,k]=increment_estimators(delta)
        squared=np.sum(delta*delta,axis=0)
        for t,mask in enumerate(top_masks):
            touched=(mask[i]|mask[j])[use]
            pair_fraction[t,k]=np.mean(touched)
            np.divide(np.sum(delta[touched]**2,axis=0),squared,out=energy[t,:,k],where=squared>0)
        if retained.sum()>=minimum_vectors and retained_counts[k]>=minimum_pairs:
            curves[3,:,k]=np.mean(difference[use&keep_pair]**2,axis=0)/2
    return dict(curves=curves,pair_counts=counts,retained_pair_counts=retained_counts,tail_energy_fraction=energy,tail_pair_fraction=pair_fraction,n=n,removed_counts=np.array(removed))
