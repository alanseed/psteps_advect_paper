"""Paired sparse E5 statistics and pre-interpolation diagnostic evaluation."""
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from stage2_matern_e5 import OUT, PARENT
from stage1_matern_velocity import empirical, pairs, EDGES
from psteps_advect.e2_sources import checksum
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BINS=np.arange(-20,20.11,.1)
GROUPS=["transport","slow","median","fast"]
RATES=GROUPS[1:]


def patch_score(img,xy):
    offsets=np.arange(-5,6)
    yy,xx=np.meshgrid(offsets,offsets,indexing="ij")
    coords=np.stack([xy[:,1,None]+yy.ravel(),xy[:,0,None]+xx.ravel()])
    patch=map_coordinates(img,coords,order=1,mode="constant",cval=np.nan)
    return patch-patch.mean(1,keepdims=True)


def one(path):
    new=json.loads(path.read_text())
    fields=[]; curves=[]; tracks=[]
    for gen,root,key in [("Matern",OUT,new["key"]),("power_law",PARENT,new["baseline_key"])]:
        p=root/"pairs"/(key+".npz")
        rec=json.loads(p.with_suffix(".json").read_text())
        assert checksum(p)==rec["payload_sha256"]
        assert rec["innovation_hashes"]==new["innovation_hashes"] and rec["seed_field_sha256"]==new["seed_field_sha256"]
        row={k:new[k] for k in ("environment","block","amplitude","rate","condition")}
        row.update(generator=gen,group=row["rate"] if row["condition"]=="evolving" else "transport",key=key)
        with np.load(p) as z:
            accepted=~z["outlier_mask"]
            mask=z["gaussian8_eligible"]
            assert np.all(accepted[mask])
            v=z["velocity_m_s"]; xy=z["xy"]; truth=z["predictions"][0,mask]; pred=z["predictions"][3,mask]
            y=v[mask]; loc=xy[mask]
            delta=y-pred; total=y-truth
            err=np.linalg.norm(delta,axis=1); total_err=np.linalg.norm(total,axis=1)
            row.update(accepted=int(accepted.sum()),eligible=len(y),
                occupied25=len(np.unique((xy[accepted]//25).astype(int),axis=0)),
                exceed10=np.mean(err>10),exceed5=np.mean(err>5),exceed20=np.mean(err>20),
                total10=np.mean(total_err>10),median_error=np.median(err),p95_error=np.quantile(err,.95))
            geom=pairs(xy[accepted])
            for i,c in enumerate("UV"):
                values=v[accepted,i]
                row.update({f"mean_{c}":values.mean(),f"sd_{c}":values.std(),f"bias8_{c}":delta[:,i].mean(),
                            f"mse8_{c}":(delta[:,i]**2).mean(),f"bias_truth_{c}":total[:,i].mean(),
                            f"mse_truth_{c}":(total[:,i]**2).mean()})
                std=(values-values.mean())/values.std()
                row[f"skew_{c}"]=(std**3).mean();row[f"excess_{c}"]=(std**4).mean()-3
                # Include tails in the normalisation even outside the displayed window.
                density=np.histogram(std,BINS)[0]/(len(std)*np.diff(BINS))
                gamma=empirical(values,geom) if len(values)>=20 else np.full(len(EDGES)-1,np.nan)
                for kind,x,arr in [("density",(BINS[1:]+BINS[:-1])/2,density),
                                    ("semivariance",(EDGES[1:]+EDGES[:-1])/2,gamma)]:
                    curves.append(pd.DataFrame(dict(key=key,generator=gen,group=row["group"],component=c,
                        kind=kind,x=x,value=arr)))
            if gen=="Matern":
                # All accepted neighbours are observable, even if truth is unavailable there.
                ix=np.flatnonzero(accepted); tree=cKDTree(xy[ix])
                dist,idx=tree.query(loc,k=7)
                nidx=np.empty((len(loc),6),int); radius=[]
                for j,original in enumerate(np.flatnonzero(mask)):
                    use=idx[j][ix[idx[j]]!=original][:6]
                    nidx[j]=ix[use]; radius.append(np.linalg.norm(xy[nidx[j]]-loc[j],axis=1).max())
                disagreement=np.linalg.norm(y-np.median(v[nidx],axis=1),axis=1)
                after=patch_score(z["after_dbr"],loc); before=patch_score(z["before_dbr"],loc+z["tracked_uv_pixels"][mask])
                denom=np.linalg.norm(after,axis=1)*np.linalg.norm(before,axis=1)
                mismatch=1-np.divide((after*before).sum(1),denom,out=np.full(len(y),np.nan),where=denom>1e-10)
                tracks.append(pd.DataFrame(dict(key=key,environment=row["environment"],block=row["block"],
                    group=row["group"],error=err,disagreement=disagreement,radius_km=radius,mismatch=mismatch,
                    weight=1/len(y)/(3 if row["group"]=="transport" else 1))))
        fields.append(row)
    return fields,pd.concat(curves),tracks[0]


def main():
    paths=sorted((OUT/"pairs").glob("*.json"))
    assert len(paths)==288
    with ProcessPoolExecutor(max_workers=5) as pool:
        results=list(pool.map(one,paths,chunksize=3))
    fields=pd.DataFrame([f for fs,_,_ in results for f in fs])
    assert len(fields)==576 and fields.eligible.min()>0
    fields.to_csv(OUT/"field_statistics.csv",index=False)
    agg=fields.groupby(["generator","group"]).mean(numeric_only=True)
    for ref in ["8","_truth"]:
        for c in "UV":
            agg[f"rmse{ref}_{c}"]=np.sqrt(agg[f"mse{ref}_{c}"])
    agg.to_csv(OUT/"group_summary.csv")
    curves=pd.concat([c for _,c,_ in results]).groupby(["generator","group","component","kind","x"]).value.agg(["mean","count"]).reset_index()
    curves.to_csv(OUT/"curves.csv",index=False)
    tracks=pd.concat([t for _,_,t in results],ignore_index=True)
    tracks.to_csv(OUT/"track_diagnostics.csv.gz",index=False)
    reports=[]
    for feature in ("disagreement","mismatch"):
        usable=tracks[np.isfinite(tracks[feature])]
        train=usable[(usable.environment%2==0)&(usable.error<=10)].sort_values(feature)
        threshold=train[feature].to_numpy()[np.searchsorted(train.weight.cumsum(),.95*train.weight.sum())]
        test=usable[usable.environment%2==1]
        for name,group in [("all",test), *test.groupby("group")]:
            alltest=tracks[tracks.environment%2==1]
            if name!="all": alltest=alltest[alltest.group==name]
            pos=group.error>10; flag=group[feature]>threshold
            w=group.weight
            reports.append(dict(feature=feature,group=name,threshold=threshold,coverage=w.sum()/alltest.weight.sum(),
                recall=w[pos&flag].sum()/w[pos].sum(),false_flag=w[~pos&flag].sum()/w[~pos].sum(),
                precision=w[pos&flag].sum()/w[flag].sum(),n=len(group)))
    pd.DataFrame(reports).to_csv(OUT/"diagnostic_transfer.csv",index=False)
    # Stratified paired resampling of blocks. Both amplitudes and matched histories stay together.
    rng=np.random.default_rng(2026120402)
    mult=np.concatenate([rng.multinomial(4,[.25]*4,size=4000) for _ in range(6)],axis=1)
    effects=[]
    for rate in RATES:
        def blockstat(gen,cond):
            a=fields[(fields.generator==gen) & (fields.rate==rate) & (fields.condition==cond)]
            return a.groupby(["environment","block"]).exceed10.mean().sort_index().to_numpy()
        for name,vals in [("Matern evolving minus transport",blockstat("Matern","evolving")-blockstat("Matern","transport")),
                          ("Matern minus power_law evolving",blockstat("Matern","evolving")-blockstat("power_law","evolving"))]:
            ci=np.quantile(mult@vals/24,[.025,.975])
            effects.append(dict(rate=rate,contrast=name,difference=vals.mean(),lo=ci[0],hi=ci[1]))
    pd.DataFrame(effects).to_csv(OUT/"paired_effects.csv",index=False)
    fig,axes=plt.subplots(2,2,figsize=(7.4,5.3),sharey="row",layout="constrained")
    for j,c in enumerate("UV"):
        for k,(kind,unit) in enumerate([("density","Standardised velocity"),("semivariance","Separation (km)")]):
            ax=axes[k,j]
            for g,style in zip(GROUPS,["-", "--", "-.", ":"]):
                a=curves.query('generator=="Matern" & component==@c & kind==@kind & group==@g')
                ax.plot(a.x,a["mean"],style,label=g,color=".12",lw=1.4)
            if k==0: ax.set_xlim(-4,4)
            ax.set(xlabel=unit,title=f"({'abcd'[2*k+j]})  {c}")
            if j==0:ax.set_ylabel("Density" if k==0 else "Standardised semivariance")
            ax.spines[["top","right"]].set_visible(False)
    axes[1,0].legend(frameon=False,fontsize=8)
    fig.savefig(OUT/"sparse_summary.pdf");fig.savefig(OUT/"sparse_summary.png",dpi=250)
    plt.close(fig)


if __name__=="__main__":
    main()
