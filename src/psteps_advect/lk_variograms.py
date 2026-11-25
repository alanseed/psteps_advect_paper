"""Event-clustered spatial diagnostics of sparse LK apparent rainfall motion."""
from .provenance import ensure_writable
import argparse
from collections import Counter
import hashlib
from io import BytesIO
import json
from importlib.metadata import version
from pathlib import Path
import shutil

import numpy as np
from scipy.spatial.distance import cdist

from pysteps_param import get_db
from .cases_io import atomic_json
from .cases_io import ResearchStore, digest
from .spatial_structure import (
    EDGES, DIRECTIONS, FINE_MID, FINE_BIN, MIN_PAIRS, MIN_VECTORS,
    field_variograms, fit_model, MODELS, bin_predictions, matern_correlation,
    ratio_curves, model_gamma,
)

ROOT=Path.home()/"data/alan/psteps_advect_data/runs/paper/lk_variograms"
FIGS=Path(__file__).resolve().parents[2]/"figs"
POPULATIONS=("accepted","tracked")
KINDS=("standardised","raw","robust")
SEED=20261124


def clean(value):
    """JSON null denotes absent estimates, including unsupported lag bins."""
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return None
    if isinstance(value,np.generic):return value.item()
    return value


def collect(db, run_id, out):
    ensure_writable(out)
    run=db.runs.find_one({"_id":run_id})
    if run is None or run["status"]!="complete":raise ValueError("Completed LK run required")
    out.mkdir(parents=True,exist_ok=False)
    ids=run["manifest"]["storm_ids"];index={s:i for i,s in enumerate(ids)}
    n=run["pairs"];shape=(n,2,2,len(DIRECTIONS),len(EDGES)-1)
    values={kind:np.full(shape,np.nan,dtype=np.float32) for kind in KINDS}
    pairs=np.zeros(shape,dtype=np.int32)
    storm_index=np.zeros(n,dtype=int);valid_times=[];inventory=[];outcomes=Counter()
    weights=np.zeros((2,2,len(DIRECTIONS),len(ids),len(FINE_MID)))
    sizes=np.zeros((n,2),dtype=int);geometry={};store=ResearchStore(db)
    for row,record in enumerate(db.pairs.find({"run_id":run_id}).sort([("storm_id",1),("valid_time",1)])):
        if row>=n:raise ValueError("Source inventory grew")
        s=index[record["storm_id"]];storm_index[row]=s;valid_times.append(str(record["valid_time"]))
        outcomes[record["outcome"]]+=1
        inventory.append([record["storm_id"],str(record["valid_time"]),str(record.get("payload_id")),record.get("payload_sha256"),record["outcome"]])
        if record["outcome"]=="unavailable":continue
        if record["outcome"]!="vectors":raise ValueError("Unexpected source outcome")
        raw=store.fs.get(record["payload_id"]).read()
        if hashlib.sha256(raw).hexdigest()!=record["payload_sha256"]:raise ValueError("Payload checksum mismatch")
        with np.load(BytesIO(raw),allow_pickle=False) as arrays:
            xy=arrays["projected_xy_m"]/1000
            velocity=arrays["velocity_m_s"]
            accepted=~arrays["outlier_mask"]
        if velocity.shape!=(record["counts"]["tracked"],2) or len(xy)!=len(velocity):
            raise ValueError("Payload count mismatch")
        for p,name in enumerate(POPULATIONS):
            mask=accepted if p==0 else np.ones(len(xy),bool)
            sizes[row,p]=mask.sum()
            statistics,count,w=field_variograms(xy[mask],velocity[mask])
            for kind in KINDS:values[kind][row,p]=statistics[kind]
            pairs[row,p]=count;weights[p,:,:,s]+=w
        # At most one uniformly hash-selected qualifying geometry per storm.
        # These cases diagnose sampling; they do not estimate climatology.
        coords=xy[accepted]
        if 40<=len(coords)<=300 and np.linalg.norm(np.ptp(coords,axis=0))>=100:
            score=hashlib.sha256(str(record["valid_time"]).encode()).hexdigest()
            if s not in geometry or score<geometry[s][0]:
                geometry[s]=(score,coords.copy(),str(record["valid_time"]))
        if (row+1)%2000==0:print(f"Spatial statistics: {row+1}/{n} pairs",flush=True)
    if sum(outcomes.values())!=n or dict(outcomes)!=run["outcomes"]:
        raise ValueError("Source inventory incomplete or changed")
    # Check the completed source run is still the same publication.
    current=db.runs.find_one({"_id":run_id})
    if current["status"]!="complete" or current["manifest_sha256"]!=run["manifest_sha256"]:
        raise ValueError("Source run changed")
    np.savez_compressed(out/"field_statistics.npz",**values,pairs=pairs,storm_index=storm_index,
        storm_ids=np.array(ids),valid_times=np.array(valid_times),distance_weights=weights,sizes=sizes)
    selected=sorted(geometry,key=lambda s:hashlib.sha256(ids[s].encode()).hexdigest())[:12]
    geo_arrays={};geo_inventory=[]
    for j,s in enumerate(selected):
        _,coords,t=geometry[s];geo_arrays[f"xy_{j}"]=coords
        geo_inventory.append({"key":f"xy_{j}","storm_id":ids[s],"valid_time":t,"vectors":len(coords)})
    np.savez_compressed(out/"geometry_samples.npz",**geo_arrays)
    metadata={"source_run":run_id,"source_manifest_sha256":run["manifest_sha256"],
        "source_pair_inventory_sha256":digest(inventory),"source_outcomes":dict(outcomes),
        "storms":len(ids),"pairs":n,"geometry_samples":geo_inventory,
        "lk_parameters":run["manifest"]["lk_parameters"],
        "minimum_vectors":MIN_VECTORS,"minimum_pairs_per_bin":MIN_PAIRS,
        "edges_km":EDGES.tolist(),"directions":DIRECTIONS,
        "weighting":"equal eligible valid-time within each lag and direction",
        "normalisation":"per time, component and population; mean and std ddof=0",
        "seed":SEED,"bootstrap_replicates":1000,"fit_bootstrap_replicates":200,
        "primary_max_lag_km":100,"distance_quadrature_km":.5,
        "parameter_order":["nugget","structured_variance","rho_km","nu"],
        "matern_convention":"z=sqrt(2*nu)*h/rho",
        "estimand":"LK-feature-sampled apparent rainfall motion over five minutes; not wind"}
    atomic_json(out/"metadata.json",metadata)
    for module in (Path(__file__),Path(__file__).with_name("spatial_structure.py")):
        shutil.copyfile(module,out/module.name)
    return metadata


def storm_totals(array, storm_index, nstorms):
    sums=np.zeros((nstorms,)+array.shape[1:]);counts=np.zeros_like(sums)
    np.add.at(sums,storm_index,np.nan_to_num(array,nan=0))
    np.add.at(counts,storm_index,np.isfinite(array).astype(float))
    return sums,counts


def summarise(out):
    ensure_writable(out)
    metadata=json.loads((out/"metadata.json").read_text());n=metadata["storms"]
    rng=np.random.default_rng(metadata["seed"])
    draws=rng.multinomial(n,np.full(n,1/n),size=metadata["bootstrap_replicates"]).astype(float)
    with np.load(out/"field_statistics.npz",allow_pickle=False) as archive:
        index=archive["storm_index"];ids=archive["storm_ids"];counts=archive["pairs"]
        weights=archive["distance_weights"]
        split=sorted(range(n),key=lambda i:hashlib.sha256(str(ids[i]).encode()).hexdigest())
        test=np.array(split[:21]);train=np.array(split[21:])
        curves={};all_sums={};all_counts={}
        for kind in KINDS:
            sums,fields=storm_totals(archive[kind],index,n)
            all_sums[kind]=sums;all_counts[kind]=fields
            aggregate=ratio_curves(sums.sum(0),fields.sum(0))
            numerator=draws@sums.reshape(n,-1);denominator=draws@fields.reshape(n,-1)
            boot=ratio_curves(numerator,denominator).reshape((len(draws),)+aggregate.shape)
            # Unsupported bins intentionally remain null; suppress only all-NaN quantile warnings.
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",RuntimeWarning)
                interval=np.nanquantile(boot,[.025,.975],axis=0)
            curves[kind]={"estimate":aggregate,"ci95":interval,"fields":fields.sum(0),
                "storms":(fields>0).sum(0)}
        pair_totals=counts.sum(0)
        # A fixed cohort checks whether lag-dependent eligibility changes the shape.
        primary=(EDGES[:-1]>=5)&(EDGES[1:]<=100)
        fixed={}
        for c,component in enumerate(("U","V")):
            data=archive["standardised"][:,0,c,0]
            eligible=np.isfinite(data[:,primary]).all(axis=1)
            fixed[component]={"fields":int(eligible.sum()),"storms":int(len(np.unique(index[eligible]))),
                "estimate":np.nanmean(data[eligible],axis=0) if eligible.any() else np.full(len(EDGES)-1,np.nan)}
        directional_matched={}
        for c,component in enumerate(("U","V")):
            data=archive["standardised"][:,0,c,1:]
            shared=np.isfinite(data).all(axis=1)
            matched=np.where(shared[:,None,:],data,np.nan)
            ds,dc=storm_totals(matched,index,n)
            denominator=draws@dc.reshape(n,-1)
            bootstrap=ratio_curves(draws@ds.reshape(n,-1),denominator).reshape(len(draws),4,-1)
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",RuntimeWarning)
                interval=np.nanquantile(bootstrap,[.025,.975],axis=0)
                contrast_ci=np.nanquantile(bootstrap[:,0]-bootstrap[:,2],[.025,.975],axis=0)
            directional_matched[component]={"estimate":ratio_curves(ds.sum(0),dc.sum(0)),
                "fields":dc.sum(0),"storms":(dc>0).sum(0),"ci95":interval,
                "grid_x_minus_grid_y_ci95":contrast_ci}
        sizes=archive["sizes"]
        support={name:{"fewer_than_20_vectors":int(np.sum((sizes[:,p]>0)&(sizes[:,p]<20))),
                       "with_at_least_20_vectors":int(np.sum(sizes[:,p]>=20))}
                 for p,name in enumerate(POPULATIONS)}
        fits={};boot_fits={};events={}
        sums=all_sums["standardised"];fields=all_counts["standardised"]
        for c,component in enumerate(("U","V")):
            y=curves["standardised"]["estimate"][0,c,0];w=weights[0,c,0].sum(0)
            fits[component]={name:fit_model(y,w,name) for name in MODELS}
            fits[component]["lag_sensitivity"]={str(cut):fit_model(y,w,"matern",max_lag=cut) for cut in (50,125)}
            raw_y=curves["raw"]["estimate"][0,c,0]
            fits[component]["raw_matern"]=fit_model(raw_y,w,"matern",
                amplitude_scale=max(float(np.nanmedian(raw_y[primary])),1e-8))
            fits[component]["robust_matern"]=fit_model(curves["robust"]["estimate"][0,c,0],w,"matern")
            fits[component]["prefilter_matern"]=fit_model(curves["standardised"]["estimate"][1,c,0],weights[1,c,0].sum(0),"matern")
            ty=ratio_curves(sums[train,0,c,0].sum(0),fields[train,0,c,0].sum(0))
            vy=ratio_curves(sums[test,0,c,0].sum(0),fields[test,0,c,0].sum(0))
            validation={}
            for name in MODELS:
                fitted=fit_model(ty,weights[0,c,0,train].sum(0),name)
                if fitted["status"]=="ok":
                    pred=bin_predictions(fitted["parameters"],weights[0,c,0,test].sum(0))
                    mask=primary&np.isfinite(vy)&np.isfinite(pred)
                    fitted["heldout_rmse"]=float(np.sqrt(np.mean((vy[mask]-pred[mask])**2)))
                validation[name]=fitted
            test_rng=np.random.default_rng(SEED+2)
            test_draws=test_rng.multinomial(len(test),np.full(len(test),1/len(test)),size=1000).astype(float)
            boot_y=ratio_curves(test_draws@sums[test,0,c,0],test_draws@fields[test,0,c,0])
            boot_w=test_draws@weights[0,c,0,test]
            errors={}
            for name,fitted in validation.items():
                if fitted["status"]!="ok":continue
                predicted=np.array([bin_predictions(fitted["parameters"],bw) for bw in boot_w])
                errors[name]=np.sqrt(np.nanmean((boot_y[:,primary]-predicted[:,primary])**2,axis=1))
                fitted["conditional_test_rmse_ci95"]=np.quantile(errors[name],[.025,.975]).tolist()
            comparisons={name:{"matern_minus_benchmark_rmse_ci95":np.quantile(errors["matern"]-error,[.025,.975]).tolist()}
                for name,error in errors.items() if name!="matern" and "matern" in errors}
            fits[component]["heldout_comparisons"]=comparisons
            fits[component]["heldout_storms"]=validation
            print(f"{component}: fitted population and held-out models",flush=True)
            samples=[]
            for b,draw in enumerate(draws[:metadata["fit_bootstrap_replicates"]]):
                by=ratio_curves(draw@sums[:,0,c,0],draw@fields[:,0,c,0])
                samples.append(fit_model(by,draw@weights[0,c,0],"matern",starts=True))
                if (b+1)%50==0:print(f"{component}: {b+1} bootstrap fits",flush=True)
            successful=np.array([v["parameters"] for v in samples if v["status"]=="ok"])
            boot_fits[component]={"samples":samples,"parameter_ci95":np.quantile(successful,[.025,.975],axis=0),
                "successful":len(successful),"boundary_count":sum(v.get("boundary",False) for v in samples)}
            event_curves=ratio_curves(sums[:,0,c,0],fields[:,0,c,0])
            events[component]={"storm_ids":ids.tolist(),"estimate":event_curves,"fields":fields[:,0,c,0]}
    result={"analysis_software_sha256":{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("lk_variograms.py","spatial_structure.py")},
        "analysis_packages":{name:version(name) for name in ("numpy","scipy","matplotlib","pymongo","pysteps-param-bom-cases")},
        "metadata":metadata,"curves":curves,"pair_counts":pair_totals,
        "fixed_cohort":fixed,"directional_matched":directional_matched,"support":support,"fits":fits,"fit_bootstrap":boot_fits,
        "event_curves":events,"holdout_storm_ids":ids[test].tolist(),"training_storm_ids":ids[train].tolist()}
    atomic_json(out/"summary.json",clean(result))
    return clean(result)


def sampling_check(out, summary, replicates=200):
    """Diagnostic Gaussian fields at observed geometries, including standardisation.

    This examines the fitted observation-space model, not LK error or rainfall
    evolution. Equal geometries here is diagnostic and is not the climatology
    estimator's equal-time weighting.
    """
    ensure_writable(out)
    rng=np.random.default_rng(SEED+1);results={};nb=len(EDGES)-1
    with np.load(out/"field_statistics.npz",allow_pickle=False) as fields:
        lookup={(str(fields["storm_ids"][storm]),str(time)):i
            for i,(storm,time) in enumerate(zip(fields["storm_index"],fields["valid_times"]))}
        observed_fields=fields["standardised"][:,0,:,0].copy()
    with np.load(out/"geometry_samples.npz",allow_pickle=False) as archive:
        for c,component in enumerate(("U","V")):
            fit=summary["fits"][component]["matern"]
            if fit["status"]!="ok":continue
            nugget,structured,rho,nu=fit["parameters"]
            per_geometry=[];matched_observed=[]
            for entry in summary["metadata"]["geometry_samples"]:
                xy=archive[entry["key"]];size=len(xy)
                covariance=structured*matern_correlation(cdist(xy,xy),nu,rho)+nugget*np.eye(size)
                root=np.linalg.cholesky(covariance+1e-10*np.eye(size))
                simulated=root@rng.normal(size=(size,replicates))
                standardised=(simulated-simulated.mean(0))/simulated.std(axis=0,ddof=0)
                from .spatial_structure import pair_geometry
                distances,_=pair_geometry(xy)
                bin_id=np.minimum(np.searchsorted(EDGES,distances,side="right")-1,nb-1)
                valid=(distances>0)&(distances<=125)
                i,j=np.triu_indices(size,1)
                curves=np.full((replicates,nb),np.nan);unnormalised=curves.copy()
                for b in range(nb):
                    selected=valid&(bin_id==b)
                    if selected.sum()<MIN_PAIRS:continue
                    curves[:,b]=np.mean((standardised[i[selected]]-standardised[j[selected]])**2,axis=0)/2
                    unnormalised[:,b]=np.mean((simulated[i[selected]]-simulated[j[selected]])**2,axis=0)/2
                per_geometry.append(curves)
                matched_observed.append(observed_fields[lookup[(entry["storm_id"],entry["valid_time"])]][c])
                # Raw simulated increments should recover the input model in expectation;
                # retain this diagnostic alongside the normalisation effect.
                entry_result={"standardised_mean":np.nanmean(curves,axis=0),
                    "unstandardised_mean":np.nanmean(unnormalised,axis=0)}
                expected=np.full(nb,np.nan);mcse=np.full(nb,np.nan)
                for b in range(nb):
                    selected=valid&(bin_id==b)
                    if selected.sum()>=MIN_PAIRS:
                        expected[b]=np.mean(model_gamma(distances[selected],fit["parameters"]))
                        mcse[b]=np.std(unnormalised[:,b],ddof=1)/np.sqrt(replicates)
                entry_result.update(unstandardised_expected=expected,unstandardised_mcse=mcse)
                results.setdefault(component,{"geometries":[]})["geometries"].append({**entry,**entry_result})
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",RuntimeWarning)
                by_rep=np.nanmean(per_geometry,axis=0)
                results[component].update(mean=np.nanmean(by_rep,axis=0),
                    matched_observed=np.nanmean(matched_observed,axis=0),
                    interval95=np.nanquantile(by_rep,[.025,.975],axis=0))
            print(f"{component}: sampling check on {len(per_geometry)} geometries x {replicates} realisations",flush=True)
    answer=clean({"seed":SEED+1,"replicates_per_geometry":replicates,
        "description":"Gaussian observation-space fields; actual accepted feature geometry; same within-field std; no LK rerun",
        "results":results})
    atomic_json(out/"sampling_check.json",answer)
    return answer


def freeze_analysis_source(out):
    """Keep each analysis revision separately from the collection snapshot."""
    ensure_writable(out)
    sources={name:Path(__file__).with_name(name).read_bytes()
             for name in ("lk_variograms.py","spatial_structure.py")}
    identity={name:hashlib.sha256(raw).hexdigest() for name,raw in sources.items()}
    target=out/"analysis_source"/digest(identity)[:16]
    target.mkdir(parents=True,exist_ok=True)
    for name,raw in sources.items():
        path=target/name
        if path.exists() and path.read_bytes()!=raw:
            raise ValueError("Archived analysis source identity conflict")
        if not path.exists():path.write_bytes(raw)
    return target


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id",default="syd_2025_fixed_lk_v1")
    parser.add_argument("--analysis-id",default="spatial_structure_v1")
    parser.add_argument("--from-cache",type=Path)
    parser.add_argument("--render-only",type=Path)
    parser.add_argument("--fig-dir",type=Path,default=FIGS)
    args=parser.parse_args(argv)
    if Path(args.analysis_id).name!=args.analysis_id or args.analysis_id in (".",".."):
        parser.error("Use a simple analysis ID")
    out=args.render_only or args.from_cache or ROOT/args.analysis_id
    if args.render_only:
        summary=json.loads((out/"summary.json").read_text())
        check=json.loads((out/"sampling_check.json").read_text())
    else:
        if not args.from_cache:collect(get_db(target_db="BOM_advection"),args.run_id,out)
        freeze_analysis_source(out)
        summary=summarise(out)
        check=sampling_check(out,summary)
    from .variogram_figures import render
    render(out,summary,check,args.fig_dir)
    print(f"Spatial diagnostics saved in {out}",flush=True)
    return 0


if __name__=="__main__":raise SystemExit(main())
