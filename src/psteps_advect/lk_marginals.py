"""Descriptive per-field Normal standardisation of stored sparse LK vectors."""
from .provenance import ensure_writable
import argparse
from collections import Counter
import csv
import hashlib
from io import BytesIO
from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import skew, kurtosis

from pysteps_param import get_db
from .cases_io import atomic_json
from .cases_io import canonical, digest, ResearchStore

PIT_EDGES=np.linspace(0,1,21)
Z_EDGES=np.linspace(-32,32,12801)
QQ_NORMAL=np.linspace(-3.5,3.5,281)
QQ_PROBS=ndtr(QQ_NORMAL)
POPULATIONS=("accepted","tracked")
ROOT=Path.home()/"data/alan/psteps_advect_data/runs/paper/lk_marginals"
FIGS=Path(__file__).resolve().parents[2]/"figs"


def standardise(values):
    """MLE scale, independently refitted in each field/component/population."""
    values=np.asarray(values,float)
    if not np.isfinite(values).all():raise ValueError("Nonfinite stored velocity")
    if len(values)<2:return None,"too_few_vectors"
    if np.ptp(values)==0:return None,"constant_component"
    scale=values.std(ddof=0)
    if not np.isfinite(scale) or scale<=0:return None,"invalid_scale"
    return (values-values.mean())/scale,None


def histogram_quantiles(hist,edges,probabilities):
    """Invert a histogram CDF, interpolating uniformly inside occupied bins.

    The z-bin width is 0.005; point quantiles and bootstrap intervals share
    this explicit numerical resolution. No random vector thinning is used.
    """
    hist=np.asarray(hist,float)
    cdf=np.r_[0,np.cumsum(hist)]
    if cdf[-1]<=0:raise ValueError("Empty distribution")
    cdf/=cdf[-1]
    j=np.searchsorted(cdf,probabilities,side="left")-1
    j=np.clip(j,0,len(hist)-1)
    fraction=np.divide(probabilities-cdf[j],cdf[j+1]-cdf[j],
        out=np.zeros_like(np.asarray(probabilities,float)),where=(cdf[j+1]>cdf[j]))
    return edges[j]+fraction*(edges[j+1]-edges[j])


def aggregate(storm_pit,storm_z,frames,draws):
    """Frame-weighted ratio estimator, with storms as bootstrap clusters."""
    denominator=frames.sum()
    if denominator<=0:raise ValueError("No eligible fields")
    pit=storm_pit.sum(0)/denominator/np.diff(PIT_EDGES)
    zhist=storm_z.sum(0)
    quantiles=histogram_quantiles(zhist,Z_EDGES,QQ_PROBS)
    boot_den=draws@frames
    if np.any(boot_den<=0):raise ValueError("Bootstrap draw with no eligible fields")
    pit_boot=(draws@storm_pit)/boot_den[:,None]/np.diff(PIT_EDGES)
    # Compute one population/component at a time to bound working memory.
    z_boot=draws@storm_z
    qq_boot=np.array([histogram_quantiles(h,Z_EDGES,QQ_PROBS) for h in z_boot])
    return {"fields":int(denominator),"pit_density":pit.tolist(),
        "pit_ci95":np.quantile(pit_boot,[.025,.975],axis=0).tolist(),
        "qq_empirical":quantiles.tolist(),
        "qq_ci95":np.quantile(qq_boot,[.025,.975],axis=0).tolist(),
        "qq_landmarks":{str(p):float(x) for p,x in zip(
            [.001,.01,.05,.5,.95,.99,.999],histogram_quantiles(zhist,Z_EDGES,np.array([.001,.01,.05,.5,.95,.99,.999])))}}


def analyse(db,run_id,out,replicates=1000,seed=20261123):
    ensure_writable(out)
    run=db.runs.find_one({"_id":run_id})
    if run is None or run["status"]!="complete":raise ValueError("Completed source run required")
    storms=run["manifest"]["storm_ids"];index={s:i for i,s in enumerate(storms)}
    shape=(2,2,len(storms))
    pit=np.zeros(shape+(len(PIT_EDGES)-1,));zh=np.zeros(shape+(len(Z_EDGES)-1,))
    frames=np.zeros(shape);vectors=np.zeros((2,2),dtype=np.int64)
    excluded=Counter();outcomes=Counter();small=Counter();identity=[]
    out.mkdir(parents=True,exist_ok=False)
    store=ResearchStore(db)
    with (out/"per_field.csv").open("w",newline="") as handle:
        columns=["storm_id","valid_time","population","component","n","excluded_reason",
                 "mean_m_s","stdev_m_s","skewness","excess_kurtosis","cov_uv_m2_s2","correlation_uv"]
        writer=csv.DictWriter(handle,fieldnames=columns);writer.writeheader()
        cursor=db.pairs.find({"run_id":run_id}).sort([("storm_id",1),("valid_time",1)])
        for number,record in enumerate(cursor,1):
            outcomes[record["outcome"]]+=1
            identity.append([record["storm_id"],str(record["valid_time"]),str(record.get("payload_id")),record.get("payload_sha256"),record["outcome"]])
            if record["outcome"]=="unavailable":continue
            if record["outcome"] not in ("vectors","no_features","no_tracks","all_rejected"):
                raise ValueError("Unexpected source outcome")
            raw=store.fs.get(record["payload_id"]).read()
            if hashlib.sha256(raw).hexdigest()!=record["payload_sha256"]:raise ValueError("Payload checksum mismatch")
            with np.load(BytesIO(raw),allow_pickle=False) as arrays:
                velocity=arrays["velocity_m_s"].copy();rejected=arrays["outlier_mask"].copy()
            if velocity.shape!=(record["counts"]["tracked"],2):raise ValueError("Vector count mismatch")
            if len(velocity)>1000 or not np.isfinite(velocity).all():raise ValueError("Invalid source vectors")
            storm=index[record["storm_id"]]
            for pop,popname in enumerate(POPULATIONS):
                v=velocity[~rejected] if popname=="accepted" else velocity
                joint=[standardise(v[:,c])[0] for c in range(2)]
                covariance=float(np.mean((v[:,0]-v[:,0].mean())*(v[:,1]-v[:,1].mean()))) if len(v)>1 else None
                correlation=float(np.mean(joint[0]*joint[1])) if all(z is not None for z in joint) else None
                for c,component in enumerate(("U","V")):
                    z,reason=standardise(v[:,c]);row={"storm_id":record["storm_id"],"valid_time":record["valid_time"],
                        "population":popname,"component":component,"n":len(v),"excluded_reason":reason,
                        "cov_uv_m2_s2":covariance,"correlation_uv":correlation}
                    if reason:
                        excluded[f"{popname}_{component}_{reason}"]+=1
                    else:
                        h,_=np.histogram(ndtr(z),PIT_EDGES);hz,_=np.histogram(z,Z_EDGES)
                        if h.sum()!=len(z) or hz.sum()!=len(z):raise ValueError("Histogram lost observations")
                        pit[pop,c,storm]+=h/len(z);zh[pop,c,storm]+=hz/len(z)
                        frames[pop,c,storm]+=1;vectors[pop,c]+=len(z)
                        small[f"{popname}_{component}"]+=len(z)<20
                        row.update(mean_m_s=float(v[:,c].mean()),stdev_m_s=float(v[:,c].std(ddof=0)),
                                   skewness=float(skew(z,bias=True)),excess_kurtosis=float(kurtosis(z,bias=True)))
                    writer.writerow(row)
            if number%4000==0:print(f"Read {number} source pairs",flush=True)
    if sum(outcomes.values())!=run["pairs"] or dict(outcomes)!=run["outcomes"]:
        raise ValueError("Source population changed or incomplete")
    settings={"schema_version":1,"source_run":run_id,"source_manifest_sha256":run["manifest_sha256"],
        "source_pair_inventory_sha256":digest(identity),"weighting":"equal_valid_time",
        "normalisation":"per_component_per_time_per_population_mean_and_std_ddof0",
        "minimum_vectors":2,"constant_component_policy":"exclude_and_report",
        "additional_support_filter":False,"bootstrap_replicates":replicates,"bootstrap_seed":seed,
        "bootstrap_unit":"whole_storm; frame-weighted ratio in every replicate",
        "z_bin_width":float(np.diff(Z_EDGES)[0]),"software_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    np.savez_compressed(out/"storm_histograms.npz",pit=pit,z=zh,frames=frames,
                        storm_ids=np.array(storms),pit_edges=PIT_EDGES,z_edges=Z_EDGES)
    rng=np.random.default_rng(seed)
    draws=rng.multinomial(len(storms),np.full(len(storms),1/len(storms)),size=replicates).astype(float)
    results={}
    for pop,name in enumerate(POPULATIONS):
        results[name]={}
        for c,component in enumerate(("U","V")):
            results[name][component]=aggregate(pit[pop,c],zh[pop,c],frames[pop,c],draws)
            results[name][component]["vectors"]=int(vectors[pop,c])
            assert np.isclose(np.dot(results[name][component]["pit_density"],np.diff(PIT_EDGES)),1)
    summary={"settings":settings,"storms":len(storms),"source_outcomes":dict(outcomes),
        "excluded":dict(excluded),"eligible_fields_with_fewer_than_20_vectors":dict(small),
        "pit_edges":PIT_EDGES.tolist(),"qq_normal":QQ_NORMAL.tolist(),"results":results}
    atomic_json(out/"summary.json",summary)
    return summary


def render(summary,figdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelsize":9,
        "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"ps.fonttype":42})
    figdir.mkdir(parents=True,exist_ok=True)
    for kind in ("pit","qq"):
        fig,axes=plt.subplots(1,2,figsize=(7.1,3.0),layout="constrained",sharey=True)
        for c,(axis,component) in enumerate(zip(axes,("U","V"))):
            accepted=summary["results"]["accepted"][component]
            if kind=="pit":
                edges=np.asarray(summary["pit_edges"])
                axis.fill_between(edges,np.r_[accepted["pit_ci95"][0],accepted["pit_ci95"][0][-1]],
                    np.r_[accepted["pit_ci95"][1],accepted["pit_ci95"][1][-1]],step="post",color=".85",linewidth=0)
                axis.axhline(1,color=".35",linestyle=":",linewidth=.9)
                for name,color,style,label in (("accepted","k","-","Accepted"),("tracked",".4","--","Pre-filter")):
                    axis.stairs(summary["results"][name][component]["pit_density"],edges,
                                color=color,linestyle=style,linewidth=1.15,label=label)
                axis.set(xlim=(0,1),xlabel="Fitted-Normal PIT probability")
                if c==0:axis.set_ylabel("Probability density")
            else:
                x=np.asarray(summary["qq_normal"])
                axis.fill_between(x,*np.asarray(accepted["qq_ci95"]),color=".85",linewidth=0)
                axis.plot(x,x,color=".35",linestyle=":",linewidth=.9)
                for name,color,style,label in (("accepted","k","-","Accepted"),("tracked",".4","--","Pre-filter")):
                    axis.plot(x,summary["results"][name][component]["qq_empirical"],color=color,
                              linestyle=style,linewidth=1.15,label=label)
                axis.set(xlim=(-3.5,3.5),xlabel="Standard Normal quantile")
                if c==0:axis.set_ylabel("Standardised velocity quantile")
            axis.text(.03,.96,f"({chr(97+c)}) {component}",transform=axis.transAxes,va="top")
        axes[0].legend(loc="lower right" if kind=="qq" else "lower center",frameon=False,fontsize=8)
        for extension in ("pdf","png"):
            fig.savefig(figdir/f"lk_marginal_{kind}.{extension}",dpi=400)
        plt.close(fig)
    s=summary;accepted=s["results"]["accepted"]
    exclusion_labels={"too_few_vectors":"fewer than two vectors",
                      "constant_component":"constant component",
                      "invalid_scale":"undefined scale"}
    exclusion_text=[]
    for key,count in s["excluded"].items():
        population,component,reason=key.split("_",2)
        exclusion_text.append(f"{population} {component}: {count:,} ({exclusion_labels[reason]})")
    common=(f"Projected-grid velocity components U and V from 2025 Sydney radar events (107 storms; source run {s['settings']['source_run']}). "
        "Each component is centred and scaled independently within each valid time and population using its mean and population standard deviation (ddof=0). "
        "Valid times have equal weight regardless of vector count; longer storms consequently contribute more valid times. "
        "Solid black curves use accepted tracks; dashed grey curves use all successfully tracked vectors before outlier rejection. "
        "Each population is standardised using its own fitted parameters. No declustering, dense interpolation or additional mask-support filtering is applied. "
        f"The accepted U analysis contains {accepted['U']['fields']:,} valid times and {accepted['U']['vectors']:,} vectors; "
        f"V contains {accepted['V']['fields']:,} valid times and {accepted['V']['vectors']:,} vectors. "
        f"Excluded component samples are {'; '.join(exclusion_text) or 'none'}. "
        f"The {s['source_outcomes'].get('unavailable',0):,} unavailable input pairs are separately excluded. "
        f"Light-grey shading gives pointwise 95% whole-storm bootstrap intervals for the accepted curve ({s['settings']['bootstrap_replicates']} replicates; seed {s['settings']['bootstrap_seed']}); "
        "the frame-weighted ratio is recomputed after resampling whole storms. These intervals describe between-event sampling uncertainty, not a Gaussian-null acceptance envelope. "
        "Parameters are estimated from the displayed samples, and spatial/temporal dependence and filtering affect interpretation; these are descriptive diagnostics, not calibrated Normality tests.")
    captions={"pit":"Normal-PIT marginal diagnostics. Panels (a) U and (b) V show 20 equal-width bins of Phi(z), with the dotted horizontal line indicating the nominal Uniform density. "+common,
        "qq":"Normal Q–Q marginal diagnostics. Panels (a) U and (b) V compare frame-weighted standardised-velocity quantiles with standard Normal quantiles; the dotted diagonal is equality. "
        "Quantiles are evaluated from a fine histogram over [-32,32] with bin width 0.005 and linear interpolation inside occupied bins. "
        "The displayed theoretical range is [-3.5,3.5]; all observations are retained in the distribution estimate, including those outside the visible quantile range. "+common}
    for kind,text in captions.items():
        (figdir/f"lk_marginal_{kind}_caption.txt").write_text(text+"\n")
    atomic_json(figdir/"lk_marginal_figures.json",{"source_settings":s["settings"],
        "render_software_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id",default="syd_2025_fixed_lk_v1")
    parser.add_argument("--analysis-id",default="normal_marginals_v1")
    parser.add_argument("--bootstrap",type=int,default=1000)
    parser.add_argument("--seed",type=int,default=20261123)
    parser.add_argument("--fig-dir",type=Path,default=FIGS)
    parser.add_argument("--render-only",type=Path,help="Render an existing summary without database access")
    args=parser.parse_args(argv)
    if args.render_only:
        import json
        summary=json.loads(args.render_only.read_text())
    else:
        if Path(args.analysis_id).name!=args.analysis_id or args.analysis_id in (".",".."):
            parser.error("Use a simple analysis ID")
        if args.bootstrap<100:parser.error("Use at least 100 bootstrap replicates")
        summary=analyse(get_db(target_db="BOM_advection"),args.run_id,ROOT/args.analysis_id,args.bootstrap,args.seed)
    render(summary,args.fig_dir)
    print(canonical({"storms":summary["storms"],"excluded":summary["excluded"],"results":{
        p:{c:{k:v for k,v in d.items() if k in ("fields","vectors","qq_landmarks")} for c,d in x.items()}
        for p,x in summary["results"].items()}}))
    return 0


if __name__=="__main__":raise SystemExit(main())
