"""Test the Sydney field-level t fit and the individual-track t family on Stage 2."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, optimize
from pysteps_param.advection._global_translation import estimate_global_translation
from psteps_advect.event_characterisation import GLOBAL_SETTINGS, global_metadata
from psteps_advect.e2_sources import checksum

ROOT=Path(__file__).resolve().parents[1]
RUN=ROOT/"results/stage2_matern_e5_v1"
OUT=ROOT/"results/stage2_student_errors_v1"
E1=Path.home()/"data/alan/psteps_advect_data/runs/paper/event_characterisation/syd_2025_characterisation_v1/per_time.csv"
GROUPS=["transport","slow","median","fast"]


def extract(path):
    r=json.loads(path.read_text())
    payload=path.with_suffix(".npz")
    assert checksum(payload)==r["payload_sha256"]
    info={k:r[k] for k in ("key","block","environment","condition","rate","amplitude")}
    info["group"]=r["rate"] if r["condition"]=="evolving" else "transport"
    with np.load(payload) as z:
        g=global_metadata(estimate_global_translation(z["after_dbr"],z["before_dbr"],**GLOBAL_SETTINGS),300.,1000.)
        accepted=z["velocity_m_s"][~z["outlier_mask"]]
        mask=z["gaussian8_eligible"]
        signed=z["velocity_m_s"][mask]-z["predictions"][3,mask]
    info.update(credible=g["credible"],correlation=g["correlation"])
    for j,c in enumerate("UV"):
        info[c]=accepted[:,j].mean()-g[c.lower()] if g["credible"] else np.nan
    return info,pd.DataFrame(dict(**{k:info[k] for k in ("key","group","environment","block")},
                                  U=signed[:,0],V=signed[:,1],w=1/len(signed)))


def fit(x,w,model):
    w=w/w.sum()
    if model=="Normal":
        loc=w@x
        return (loc,np.sqrt(w@(x-loc)**2))
    med=x[np.argsort(x)[np.searchsorted(w[np.argsort(x)].cumsum(),.5)]]
    if model=="Laplace":
        return (med,w@abs(x-med))
    def loss(theta):
        df,loc,scale=np.exp(theta[0]),theta[1],np.exp(theta[2])
        return -np.sum(w*stats.t.logpdf(x,df,loc,scale))
    sols=[optimize.minimize(loss,[np.log(nu),med,np.log(np.median(abs(x-med))+.001)],
                            method="L-BFGS-B",bounds=[(-5,10),(None,None),(-14,10)]) for nu in (1,4)]
    best=min((s for s in sols if s.success),key=lambda s:s.fun)
    return (np.exp(best.x[0]),best.x[1],np.exp(best.x[2]))


def main():
    OUT.mkdir(exist_ok=True)
    paths=sorted((RUN/"pairs").glob("*.json"))
    assert len(paths)==288
    with ProcessPoolExecutor(max_workers=8) as pool:
        data=list(pool.map(extract,paths,chunksize=3))
    field=pd.DataFrame([f for f,t in data])
    field.to_csv(OUT/"field_residuals.csv",index=False)
    tracks=pd.concat([t for f,t in data],ignore_index=True)
    assert len(tracks)==43654
    field=field[field.credible].assign(w=1.)
    syd=pd.read_csv(E1,low_memory=False).dropna(subset=["mean_u_minus_global","mean_v_minus_global"])
    base={c:stats.t.fit(syd[f"mean_{c.lower()}_minus_global"]) for c in "UV"}
    rows=[]; blockrows=[]
    models={"Normal":stats.norm,"Laplace":stats.laplace,"Student t":stats.t}
    for unit,source in [("field",field),("track",tracks)]:
        for group in ["all",*GROUPS]:
            subset=source if group=="all" else source[source.group==group]
            train=subset[subset.environment%2==0]; test=subset[subset.environment%2==1]
            for c in "UV":
                w=train.w.to_numpy(); wt=test.w.to_numpy()
                if unit=="track" and group=="all":
                    w=w/np.where(train.group=="transport",3,1)
                    wt=wt/np.where(test.group=="transport",3,1)
                x=train[c].to_numpy();y=test[c].to_numpy()
                candidates={m:(dist,fit(x,w,m)) for m,dist in models.items()}
                if unit=="field":
                    nu,loc,s=base[c]
                    candidates["Sydney frozen t"]=(stats.t,(nu,-loc,s))
                for m,(dist,params) in candidates.items():
                    logs=dist.logpdf(y,*params)
                    row=dict(unit=unit,group=group,component=c,model=m,ntrain=len(x),ntest=len(y),
                             df=params[0] if dist==stats.t else np.nan,loc=params[-2],scale=params[-1],
                             logscore=np.average(logs,weights=wt))
                    for cutoff in (2,5,10,20,50):
                        row[f"pred{cutoff}"]=dist.sf(cutoff,*params)+dist.cdf(-cutoff,*params)
                        row[f"obs{cutoff}"]=np.average(abs(y)>cutoff,weights=wt)
                    rows.append(row)
                    b=pd.DataFrame(dict(environment=test.environment,block=test.block,weight=wt,
                                       weighted_log=wt*logs,tail=wt*(abs(y)>10))).groupby(["environment","block"]).sum()
                    for (e,i),r in b.iterrows():
                        blockrows.append(dict(unit=unit,group=group,component=c,model=m,env=e,block=i,**r.to_dict()))
    pd.DataFrame(rows).to_csv(OUT/"transfer.csv",index=False)
    pd.DataFrame(blockrows).to_csv(OUT/"transfer_blocks.csv",index=False)
    (OUT/"sources.json").write_text(json.dumps(dict(sydney_sha256=checksum(E1),sydney_n=len(syd),sydney_fit=base,
        script_sha256=checksum(__file__),verified_run=checksum(RUN/"verification.json")),indent=2)+"\n")

if __name__=="__main__":main()
