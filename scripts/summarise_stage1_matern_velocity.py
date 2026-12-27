"""Paired held-out storm uncertainty and figure for Matérn generator controls."""
import json
from hashlib import sha256
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from stage1_matern_velocity import ARCH, OUT, PRIMARY, SHORT, EDGES, BASE, SEED, avg


def main():
    inv=pd.read_csv(OUT/"inventory.csv").query("split==1")
    test=np.load(OUT/"simulation_1.npz")
    target=test["target"]
    np.testing.assert_array_equal(inv.row,test["rows"])
    params=test["candidates"]
    simulated=test["curves"].mean(axis=2)
    with np.load(ARCH/"field_statistics.npz") as a:
        obs=a["standardised"][:,0,:,0].astype(float)
        storm_per_row=a["storm_ids"][a["storm_index"]]
    storms=sorted(inv.storm.unique())
    counts, sums, predcounts, predsums=[],[],[],[]
    for storm in storms:
        s=obs[storm_per_row==storm]
        sums.append(np.nansum(s,axis=0))
        counts.append(np.isfinite(s).sum(axis=0))
        sel=(inv.storm==storm).to_numpy()
        weight=inv.weight.to_numpy()[sel,None]
        pred=simulated[:,sel,:]
        predcounts.append((np.isfinite(pred)*weight).sum(axis=1))
        predsums.append(np.nansum(pred*weight,axis=1))
    def aggregate(sums, counts, draws):
        num=np.einsum("ds,scb->dcb",draws,sums)
        den=np.einsum("ds,scb->dcb",draws,counts)
        return np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
    rng=np.random.default_rng([SEED,2026])
    draws=np.vstack([np.ones(len(storms)),rng.multinomial(len(storms),[1/len(storms)]*len(storms),size=2000)])
    ys=aggregate(sums,counts,draws)
    yhat=aggregate(predsums,predcounts,draws)
    np.testing.assert_allclose(ys[0],target,equal_nan=True)
    diff=yhat[:,:,None,:]-ys[:,None,:,:]
    scores=np.sqrt(np.mean(diff[:,:,:,PRIMARY]**2,axis=(2,3)))
    centre=(EDGES[:-1]+EDGES[1:])/2
    out=[]
    for j,h in enumerate(centre):
        if EDGES[j]<5: continue
        for ci,label in enumerate("UV"):
            lo,hi=np.quantile(diff[1:,0,ci,j],[.025,.975])
            out.append(dict(component=label,h_km=h,observed=target[ci,j],selected=yhat[0,0,j],
                starting=yhat[0,-1,j],selected_minus_observed_lo=lo,selected_minus_observed_hi=hi))
    pd.DataFrame(out).to_csv(OUT/"heldout_curves.csv",index=False)
    geom_obs=np.array([avg(obs[inv.row,c],inv.weight.to_numpy()) for c in range(2)])
    report=dict(geometries=len(inv),test_storms=len(storms),parameters=params.tolist(),
        primary_rmse=scores[0].tolist(),primary_rmse_ci=np.quantile(scores[1:],[.025,.975],axis=0).T.tolist(),
        improvement=float(scores[0,-1]-scores[0,0]),
        improvement_ci=np.quantile(scores[1:,-1]-scores[1:,0],[.025,.975]).tolist(),
        observed_uv_rmse=float(np.sqrt(np.mean(np.diff(target[:,PRIMARY],axis=0)**2))),
        selected_to_matched_observations_rmse=float(np.sqrt(np.mean((yhat[0,0,PRIMARY]-geom_obs[:,PRIMARY])**2))),
        matched_to_full_observations_rmse=float(np.sqrt(np.mean((geom_obs[:,PRIMARY]-target[:,PRIMARY])**2))))
    (OUT/"heldout_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    fig,axes=plt.subplots(1,2,figsize=(8,3.6),sharey=True,layout="constrained")
    for c,ax in enumerate(axes):
        visible=EDGES[:-1]>=5
        ax.axvspan(30,100,color=".94",label="Selection interval")
        ax.plot(centre[visible],target[c,visible],"ko",ms=3.5,label="Sydney sparse LK")
        ax.plot(centre[visible],yhat[0,0,visible],color="#225b80",label="Selected latent model + Gaussian8")
        ax.plot(centre[visible],yhat[0,-1,visible],"--",color=".4",label="Starting model + Gaussian8")
        ax.set(xlabel="Separation (km)",title=f"({'ab'[c]})  {'UV'[c]}",xlim=(0,125),ylim=(0,None))
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("Standardised semivariance")
    axes[0].legend(frameon=False,fontsize=8)
    fig.savefig(OUT/"heldout_semivariograms.pdf")
    fig.savefig(OUT/"heldout_semivariograms.png",dpi=240)
    plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
