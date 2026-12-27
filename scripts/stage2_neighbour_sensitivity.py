"""Check false flags for valid local motion departures and uncertain support."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from stage2_matern_e5 import OUT


def wquant(frame,col,q):
    a=frame.sort_values(col)
    return a[col].to_numpy()[np.searchsorted(a.weight.cumsum(),q*a.weight.sum())]


def main():
    tracks=pd.read_csv(OUT/"track_diagnostics.csv.gz")
    pieces=[]
    for key,frame in tracks.groupby("key",sort=False):
        with np.load(OUT/"pairs"/(key+".npz")) as z:
            keep=np.flatnonzero(~z["outlier_mask"]); selected=np.flatnonzero(z["gaussian8_eligible"])
            xy=z["xy"]; observed=z["velocity_m_s"]; truth=z["predictions"][3]
            _,neighbours=cKDTree(xy[keep]).query(xy[selected],k=7)
            near=np.array([keep[ix][keep[ix]!=idx][:6] for idx,ix in zip(selected,neighbours)])
            departure=np.linalg.norm(truth[selected]-np.median(truth[near],axis=1),axis=1)
            np.testing.assert_allclose(np.linalg.norm(observed[selected]-np.median(observed[near],axis=1),axis=1),
                                       frame.disagreement,atol=1e-10)
        pieces.append(frame.assign(truth_departure=departure))
    full=pd.concat(pieces)
    train=full[(full.environment%2==0)&(full.error<=10)]
    thresh=wquant(train,"disagreement",.95)
    cut=wquant(train[np.isfinite(train.truth_departure)],"truth_departure",.90)
    radius_cut=wquant(train,"radius_km",.90)
    test=full[(full.environment%2==1)&(full.error<=10)]
    out=[]
    for name,mask in {"all":np.ones(len(test),bool),"top_true_departure":test.truth_departure>=cut,
            "ordinary_true_departure":test.truth_departure<cut,"unknown_true_departure":test.truth_departure.isna(),
            "widest_neighbours":test.radius_km>=radius_cut,"closer_neighbours":test.radius_km<radius_cut}.items():
        sub=test[mask]
        out.append(dict(subgroup=name,n=len(sub),weighted_fraction=sub.weight.sum()/test.weight.sum(),
            false_flag=np.average(sub.disagreement>thresh,weights=sub.weight) if len(sub) else np.nan,
            truth_departure_cut_m_s=cut,radius_cut_km=radius_cut))
    pd.DataFrame(out).to_csv(OUT/"neighbour_sensitivity.csv",index=False)

if __name__=="__main__":main()
