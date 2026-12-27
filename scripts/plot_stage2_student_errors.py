"""Plot empirical tail calibration and estimate uncertainty over held-out blocks."""
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from stage2_student_errors import OUT,RUN

def main():
    field=pd.read_csv(OUT/"field_residuals.csv").query("credible").assign(w=1.)
    records=[]
    for path in sorted((RUN/"pairs").glob("*.npz")):
        with np.load(path) as z:
            keep=z["gaussian8_eligible"]
            y=z["velocity_m_s"][keep]-z["predictions"][3,keep]
        factor=3 if path.stem.endswith("_transport") else 1
        records.append(pd.DataFrame(dict(environment=int(path.stem.split("_")[0][1:]),U=y[:,0],V=y[:,1],w=1/(len(y)*factor))))
    track=pd.concat(records)
    fits=pd.read_csv(OUT/"transfer.csv").query('group=="all"')
    blocks=pd.read_csv(OUT/"transfer_blocks.csv").query('group=="all"')
    mult=np.concatenate([np.random.default_rng([20261204,e]).multinomial(4,[.25]*4,size=4000)
                         for e in [1,3,5]],axis=1)
    scores=[]
    fig,axes=plt.subplots(2,2,figsize=(7.4,5.9),sharex=True,sharey=True,layout="constrained")
    x=np.geomspace(.5,100,140)
    for i,(unit,src) in enumerate([("field",field),("track",track)]):
        for j,c in enumerate("UV"):
            ax=axes[i,j]
            for parity,label,style,color in [(0,"Development","--",".55"),(1,"Transfer","-","black")]:
                s=src[src.environment%2==parity]
                y=np.array([np.average(abs(s[c])>v,weights=s.w) for v in x])
                ax.plot(x[y>0],y[y>0],style,c=color,lw=1.2,label=label)
            f=fits[(fits.unit==unit)&(fits.component==c)]
            for model,color,style in [("Student t","#26678a","-."),("Sydney frozen t","#9b5b25",":")]:
                sub=f[f.model==model]
                if not len(sub):continue
                r=sub.iloc[0];p=(r.df,r['loc'],r.scale)
                ax.plot(x,t.sf(x,*p)+t.cdf(-x,*p),ls=style,c=color,label=model)
                np.testing.assert_allclose(t.sf(10,*p)+t.cdf(-10,*p),r.pred10)
                test=src[src.environment%2==1]
                np.testing.assert_allclose(np.average(abs(test[c])>10,weights=test.w),r.obs10)
            b=blocks[(blocks.unit==unit)&(blocks.component==c)]
            bt=b[b.model=="Student t"].sort_values(["env","block"])
            wt=bt.weight.to_numpy()
            for model in ["Laplace","Normal"]:
                alt=b[b.model==model].sort_values(["env","block"])
                diff=(bt.weighted_log.to_numpy()-alt.weighted_log.to_numpy())
                lo,hi=np.quantile((mult@diff)/(mult@wt),[.025,.975])
                scores.append(dict(unit=unit,component=c,comparison="t minus "+model,logscore_gain=diff.sum()/wt.sum(),lo=lo,hi=hi))
            ax.set(xscale="log",yscale="log",ylim=(1e-4,1),title=f"({'abcd'[2*i+j]})  {unit.capitalize()} {c}")
            if j==0:ax.set_ylabel("Exceedance probability")
            if i==1:ax.set_xlabel("Absolute component residual (m/s)")
            ax.axvline(10,c=".65",lw=.7)
    axes[0,0].legend(fontsize=8,frameon=False)
    fig.savefig(OUT/"tail_calibration.pdf")
    fig.savefig(OUT/"tail_calibration.png",dpi=240)
    pd.DataFrame(scores).to_csv(OUT/"paired_logscore.csv",index=False)

if __name__=="__main__":main()
