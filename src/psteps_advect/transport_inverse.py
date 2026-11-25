"""Stage1: transport-only observation calibration of latent Gaussian motion.

Stage2 freezes this generator before testing brightness-constancy violations.
No rainfall AR evolution, temporal burn-in, classifier or database write enters
Stage1. Candidate and scientifically accepted generator manifests are distinct.
"""
from .provenance import ensure_writable
from concurrent.futures import ProcessPoolExecutor,as_completed
from copy import deepcopy
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import argparse
import fcntl
import inspect
import json
import shutil
import warnings
import cv2
import numpy as np
from pysteps_param.advection.sparse import extract_sparse_vectors
from .cases_io import atomic_json
from .lk_variograms import clean
from .lk_inverse import fit_curve,BINS,encode_report
from .synthetic_lk import ROOT,load_generator,sample
from .lk_sampling_attribution import sparse_curves
from .transport_reference import invert_transport
from .validate_motion_generator import geometry,ordinary_s2
from .spatial_structure import EDGES

ARCHIVE=Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_inverse/transport_only_v1'
SOURCE=Path.home()/'data/alan/psteps_advect_data/runs/lk_inverse/q2_chi30_v1'
OBSERVED=Path.home()/'data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1'


def checksum(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def median_curve(samples,minimum_members):
    """Median across field curves, requiring fixed-bin support before fitting."""
    values=np.asarray(samples,float);counts=np.isfinite(values).sum(0)
    if np.any(counts[BINS]<minimum_members):raise ValueError('Insufficient member support in fixed objective bins')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning);result=np.nanmedian(values,axis=0)
    if np.any(~np.isfinite(result[BINS])) or np.any(result[BINS]<=0):raise ValueError('Nonpositive median curve')
    return result,counts


def jobs(c):
    return [dict(stage=stage,beta=float(beta),member=member)
            for stage,betas,n in [('calibration',c['beta_grid'],c['calibration_members']),
                                 ('validation',c['validation_betas'],c['validation_members'])]
            for beta in betas for member in range(n)]


def job_key(job):
    return f"{job['stage']}_b{job['beta']:.4f}_m{job['member']:03d}"


def seeds_for(c,job):
    # Common random numbers across beta; disjoint namespaces for validation.
    stage=0 if job['stage']=='calibration' else 1
    return np.random.SeedSequence([c['master_seed'],stage,job['member']]).generate_state(2).tolist()


def observed_target(selected):
    metadata=json.loads((OBSERVED/'metadata.json').read_text());previous=json.loads((OBSERVED/'summary.json').read_text())
    with np.load(OBSERVED/'field_statistics.npz',allow_pickle=False) as z:
        ids=z['storm_ids'];ix=np.flatnonzero(ids==selected)
        if len(ix)!=1:raise ValueError('Selected storm not found')
        mask=z['storm_index']==ix[0]
        standard=z['standardised'][mask,0,:,0,:].astype(float)
        raw=z['raw'][mask,0,:,0,:].astype(float)
        shared=2*standard.mean(1);target,counts=median_curve(shared,20)
        variances=np.divide(raw,standard,out=np.full_like(raw,np.nan),where=standard>0)
        physical_sd=np.sqrt(np.nanmedian(variances[:,:,BINS],axis=2))
        # Fixed storm holdouts from the prior observational analysis. They are
        # environmental transfer diagnostics, not an identically conditioned target.
        holdout={}
        for storm in previous['holdout_storm_ids']:
            if storm==selected:continue
            j=int(np.flatnonzero(ids==storm)[0]);use=z['storm_index']==j
            curves=2*z['standardised'][use,0,:,0,:].astype(float).mean(1)
            try:curve,count=median_curve(curves,1)
            except ValueError:continue
            holdout[storm]=dict(curve=clean(curve),counts=count.tolist())
        observed=dict(storm_id=selected,curve=clean(target),q25=clean(np.nanquantile(shared,.25,axis=0)),
            q75=clean(np.nanquantile(shared,.75,axis=0)),eligible_fields=counts.tolist(),
            median_component_sd_m_s=np.nanmedian(physical_sd,axis=0).tolist(),
            valid_times=z['valid_times'][mask].tolist(),holdout_storms=holdout,
            weighting='Equal U/V after separate per-field standardisation, then median eligible valid-times; no classifier/truth-based removal.',
            source_run=metadata['source_run'],source_manifest_sha256=metadata['source_manifest_sha256'],
            source_sha256=checksum(OBSERVED/'field_statistics.npz'),metadata_sha256=checksum(OBSERVED/'metadata.json'),
            prior_holdout_split_sha256=checksum(OBSERVED/'summary.json'))
    return observed


def configure(out,smoke=False):
    ensure_writable(out)
    if out.exists():raise ValueError('Configuration requires a new archive')
    old=json.loads((SOURCE/'experiment.json').read_text());base=deepcopy(old['base'])
    # Fresh spatial initial rainfall; temporal coefficients are unused.
    base['model']['generator']['rainfield']['burn_in_timesteps']=0
    selected=old['observed_provenance']['storm_id'];target=observed_target(selected)
    c=dict(schema_version=1,name='transport_only_smoke_v1' if smoke else 'transport_only_v1',stage=1,
        engineering_smoke=smoke,master_seed=2026112304,base=base,
        beta_grid=[2.2,3.4] if smoke else np.round(np.arange(2.2,3.401,.2),4).tolist(),
        validation_betas=[2.7] if smoke else [2.3,2.7,3.1],calibration_members=2 if smoke else 32,
        validation_members=2 if smoke else 32,minimum_members=1 if smoke else 24,
        target=target,bootstrap_replicates=20 if smoke else 500,
        acceptance=dict(max_observed_log_rmse=.15,max_recovery_mae=.10,max_recovery_error=.20,
                        component_sd_ratio_bounds=[.75,1.25],compatible_log_rmse_slack=.05),
        design='Fresh calibrated1000km spatial rain independent of direct250km motion; periodic motion halo; second image exclusively semilagrangian advection; no AR evolution or burn-in. Fixed operational LK. All outcomes retained.',
        interpretation='Conditional transport-only observation-calibrated generator; no unique latent-spectrum or wind inference. Stage2 changes evolution after freezing Stage1.',
        packages={p:version(p) for p in ['numpy','scipy','pysteps','pysteps-param','opencv-python']})
    out.mkdir(parents=True);(out/'trials').mkdir();shutil.copy2(SOURCE/'stochastic_event_frozen.py',out/'stochastic_event_frozen.py')
    atomic_json(out/'experiment.json',clean(c))
    if not smoke:atomic_json(ROOT/'configs/experiments/transport_inverse_v1.json',clean(c))
    return c


def make_motion(g,c,beta,rng):
    means=c['base']['motion']['mean_velocity_m_s'];sd=c['base']['motion']['stdev_velocity_m_s']
    return np.array([g.generate_power_law_gaussian_field((250,250),beta,means[i],sd[i],rng) for i in range(2)])


def generate_trial(out,c,job):
    cv2.setNumThreads(1);g=load_generator(out/'stochastic_event_frozen.py',c['base']['generator_sha256']);base=c['base']
    model=g.parse_event_model(base['model'],base['domain'],base['cascade']);params=g.prepare_rain_parameters(base['rain_parameters'],model)
    if (model.parent_rows,model.parent_cols,model.target_rows,model.target_cols)!=(1000,1000,250,250):raise ValueError('Unexpected domain')
    seeds=seeds_for(c,job);rain_rng=np.random.default_rng(seeds[0]);motion_rng=np.random.default_rng(seeds[1])
    motion=make_motion(g,c,job['beta'],motion_rng)
    parent=np.pad(motion,((0,0),(375,375),(375,375)),mode='wrap');factor=model.timestep_seconds/model.pixel_size_m
    initial=g._new_rain_field(model,params,rain_rng)
    after,backward=g.extrapolation.get_method('semilagrangian')(initial,parent*factor,1,outval=-.1,return_displacement=True)
    crop=(model.row_slice,model.column_slice);images=np.stack([initial[crop],after[0][crop]])
    tracked=extract_sparse_vectors(images,parameters=deepcopy(base['tracking_parameters']))
    xy=np.asarray(tracked.xy,float);velocity=np.asarray(tracked.uv,float)/factor
    delta,reference=invert_transport(backward,xy+375);truth=delta/factor
    yy,xx=np.indices((250,250));locations=np.column_stack([xx.ravel(),yy.ravel()]).astype(float)
    displacement,dense_reference=invert_transport(backward,locations+375)
    dense=displacement.T.reshape(2,250,250)/factor;sd=dense.reshape(2,-1).std(1)
    accepted=~tracked.outlier_mask
    common,own,counts=sparse_curves(xy[accepted],truth[accepted],velocity[accepted],sd)
    geom=geometry(250);full=np.array([ordinary_s2((a-a.mean())/s,geom) for a,s in zip(dense,sd)])
    fitted_velocity=velocity[accepted]
    sample_sd=fitted_velocity.std(0) if len(fitted_velocity)>1 else np.full(2,np.nan)
    # Own-component standardisation matches the observable target. Common-scale
    # truth controls remain separate, preserving exact attribution diagnostics.
    report=dict(job=job,seeds=seeds,detected=len(tracked.detected_xy),tracked=len(xy),accepted=int(accepted.sum()),
        war=float(np.mean(images[0]>=0)),reference=reference,dense_reference=dense_reference,
        component_sd_m_s=sample_sd,component_mean_m_s=fitted_velocity.mean(0) if len(fitted_velocity) else [np.nan,np.nan],
        outcome='supported' if np.all(np.isfinite(own[1,:,BINS])) else 'unsupported',
        rmse_m_s=float(np.sqrt(np.mean((fitted_velocity-truth[accepted])**2))) if len(fitted_velocity) else None,
        resolved_parameters=params.to_dict())
    return dict(images_dbr=images.astype('f4'),prescribed_velocity=motion.astype('f4'),interval_velocity=dense.astype('f4'),
        detected_xy=tracked.detected_xy,xy=xy,velocity_m_s=velocity,truth_velocity_m_s=truth,
        outlier_mask=tracked.outlier_mask,pair_counts=counts,own_s2=own,common_s2=common,dense_s2=full,
        component_sd_m_s=sample_sd,report_json=np.array(encode_report(report)))


def execute_job(arguments):
    out,c,job=arguments;out=Path(out);key=job_key(job);path=out/'trials'/f'{key}.npz';record=path.with_suffix('.json')
    if record.exists():
        info=json.loads(record.read_text())
        if not path.exists() or checksum(path)!=info['sha256'] or info['job']!=job:raise ValueError(f'Invalid checkpoint {key}')
        return key
    values=generate_trial(out,c,job);temp=path.with_suffix('.tmp')
    with temp.open('wb') as handle:np.savez_compressed(handle,**values)
    temp.replace(path);atomic_json(record,dict(job=job,sha256=checksum(path)))
    return key


def execution_identity(out,c):
    import pysteps_param.advection._sparse_lk as sparse_module
    import pysteps.tracking.lucaskanade as lk_module
    from pysteps_param import gen_calibrated_stoch_field
    sources=[Path(__file__),Path(inspect.getsourcefile(invert_transport)),Path(inspect.getsourcefile(sparse_curves)),
        Path(inspect.getsourcefile(sample)),Path(inspect.getsourcefile(ordinary_s2)),Path(inspect.getsourcefile(fit_curve)),
        Path(inspect.getsourcefile(sparse_module)),Path(inspect.getsourcefile(lk_module)),
        Path(inspect.getsourcefile(gen_calibrated_stoch_field)),out/'stochastic_event_frozen.py']
    identity=dict(config_sha256=checksum(out/'experiment.json'),sources={str(p):checksum(p) for p in sources})
    path=out/'execution.json'
    if path.exists() and json.loads(path.read_text())!=identity:raise ValueError('Execution changed; use a new archive')
    atomic_json(path,identity);snapshots=out/'source';snapshots.mkdir(exist_ok=True)
    for p in sources:shutil.copy2(p,snapshots/p.name)
    return identity


def run(out,workers=4,max_jobs=None):
    ensure_writable(out)
    with (out/'.coordinator.lock').open('a+') as lock:
        try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error:raise ValueError('Another coordinator owns this archive') from error
        try:
            c=json.loads((out/'experiment.json').read_text());execution_identity(out,c);inventory=jobs(c)
            # Verify published checkpoints in workers, even on a complete resume.
            selected=inventory if max_jobs is None else inventory[:max_jobs]
            failures=[];atomic_json(out/'status.json',dict(status='running',expected=len(inventory),requested=len(selected)))
            with ProcessPoolExecutor(max_workers=workers) as pool:
                futures={pool.submit(execute_job,(str(out),c,j)):j for j in selected}
                for number,future in enumerate(as_completed(futures),1):
                    try:print(f'{future.result()} complete ({number}/{len(selected)})',flush=True)
                    except Exception as error:
                        failures.append(dict(job=futures[future],error=repr(error)))
                    atomic_json(out/'status.json',dict(status='running',processed=number,requested=len(selected),failures=failures))
            if failures:raise ValueError(f'{len(failures)} trial failures; see status.json')
            if max_jobs is not None:
                atomic_json(out/'status.json',dict(status='partial',requested=len(selected),expected=len(inventory)));return
            analyse(out,c)
        except Exception as error:
            previous=json.loads((out/'status.json').read_text()) if (out/'status.json').exists() else {}
            atomic_json(out/'status.json',dict(**{k:v for k,v in previous.items() if k not in ['status','error']},status='failed',error=repr(error)))
            raise


def bracket_interpolate(grid,values,beta):
    """Physical ancillary statistics; interpolate without altering the S2 fit."""
    i=min(max(np.searchsorted(grid,beta)-1,0),len(grid)-2);fraction=(beta-grid[i])/(grid[i+1]-grid[i])
    return values[i]*(1-fraction)+values[i+1]*fraction


def acceptance_checks(c,fit,recovery,sd_ratio):
    a=c['acceptance'];errors=np.array([r['error'] for r in recovery])
    return dict(scientific_ensemble=not c['engineering_smoke'],observed_shape=fit['log_rmse']<=a['max_observed_log_rmse'],
        interior=not fit['boundary'],resolved_response=not fit['flat_forward_response'],
        recovery_mae=bool(np.mean(abs(errors))<=a['max_recovery_mae']),
        recovery_max=bool(np.max(abs(errors))<=a['max_recovery_error']),
        physical_spread=bool(np.isfinite(sd_ratio).all() and np.all(sd_ratio>=a['component_sd_ratio_bounds'][0]) and np.all(sd_ratio<=a['component_sd_ratio_bounds'][1])))


def compatible_intervals(grid,mask):
    """Retain disconnected compatible sets instead of filling their gaps."""
    indices=np.flatnonzero(mask)
    return [[float(grid[g[0]]),float(grid[g[-1]])]
            for g in np.split(indices,np.flatnonzero(np.diff(indices)>1)+1) if len(g)]


def analyse(out,c=None):
    ensure_writable(out)
    c=c or json.loads((out/'experiment.json').read_text());groups={};spreads={};reports=[];member_hashes={}
    for job in jobs(c):
        path=out/'trials'/f'{job_key(job)}.npz';record=json.loads(path.with_suffix('.json').read_text())
        if record['job']!=job or checksum(path)!=record['sha256']:raise ValueError('Incomplete or changed inventory')
        member_hashes[path.name]=record['sha256']
        with np.load(path,allow_pickle=False) as z:
            group=(job['stage'],job['beta']);groups.setdefault(group,[]).append(z['own_s2'][1].mean(0))
            spreads.setdefault(group,[]).append(z['component_sd_m_s'])
            reports.append(json.loads(str(z['report_json'])))
    grid=np.array(c['beta_grid']);forward=[];counts=[]
    for beta in grid:
        curve,count=median_curve(groups['calibration',beta],c['minimum_members']);forward.append(curve);counts.append(count)
    forward=np.array(forward);target=np.array(c['target']['curve'],dtype=float);fit=fit_curve(grid,forward,target)
    recovery=[]
    for beta in c['validation_betas']:
        observed,count=median_curve(groups['validation',beta],c['minimum_members']);result=fit_curve(grid,forward,observed)
        recovery.append(dict(input_beta=beta,recovered_beta=result['beta'],error=result['beta']-beta,
            boundary=result['boundary'],log_rmse=result['log_rmse'],curve=observed,eligible_members=count))
    # Paired resampling across candidate betas preserves common phase/rain seeds.
    rng=np.random.default_rng(c['master_seed']+11);bootstrap=[]
    for _ in range(c['bootstrap_replicates']):
        indices=rng.integers(0,c['calibration_members'],c['calibration_members'])
        try:
            curves=np.array([median_curve(np.array(groups['calibration',b])[indices],c['minimum_members'])[0] for b in grid])
            bootstrap.append(fit_curve(grid,curves,target)['beta'])
        except ValueError:bootstrap.append(np.nan)
    physical=np.array([np.nanmedian(spreads['calibration',b],axis=0) for b in grid])
    predicted_sd=bracket_interpolate(grid,physical,fit['beta']);sd_ratio=predicted_sd/np.array(c['target']['median_component_sd_m_s'])
    checks=acceptance_checks(c,fit,recovery,sd_ratio)
    candidates=np.linspace(grid[0],grid[-1],601);profile=[]
    for beta in candidates:
        i=min(max(np.searchsorted(grid,beta)-1,0),len(grid)-2);f=(beta-grid[i])/(grid[i+1]-grid[i]);prediction=np.exp((1-f)*np.log(forward[i,BINS])+f*np.log(forward[i+1,BINS]))
        profile.append(float(np.sqrt(np.mean((np.log(prediction)-np.log(target[BINS]))**2))))
    compatible=candidates[np.array(profile)<=fit['log_rmse']+c['acceptance']['compatible_log_rmse_slack']]
    intervals=compatible_intervals(candidates,np.array(profile)<=fit['log_rmse']+c['acceptance']['compatible_log_rmse_slack'])
    transfer={}
    for storm,v in c['target']['holdout_storms'].items():
        y=np.array(v['curve'],dtype=float);transfer[storm]=float(np.sqrt(np.mean((np.log(fit['prediction'][BINS])-np.log(y[BINS]))**2)))
    summary=dict(engineering_smoke=c['engineering_smoke'],fit=fit,recovery=recovery,checks=checks,
        adoption='accepted' if all(checks.values()) else 'candidate_only',
        forward_curves=forward,eligible_calibration_members=counts,bootstrap_betas=bootstrap,
        forward_mc_percentiles=np.nanquantile(bootstrap,[.025,.5,.975]),bootstrap_unavailable=int(np.isnan(bootstrap).sum()),
        compatible_beta_range=[float(compatible.min()),float(compatible.max())],
        compatible_beta_intervals=intervals,
        compatible_meaning='LogRMSE within best+.05; descriptive tolerance set, not a confidence interval or unique latent inference.',
        predicted_component_sd_m_s=predicted_sd,observed_component_sd_m_s=c['target']['median_component_sd_m_s'],
        component_sd_ratio=sd_ratio,holdout_storm_log_rmse=transfer,
        external_validation_scope='Unseen storm environments; diagnostic transfer only, not the selected-environment acceptance gate.',
        war_range=[min(r['war'] for r in reports),max(r['war'] for r in reports)],
        accepted_vector_range=[min(r['accepted'] for r in reports),max(r['accepted'] for r in reports)],
        reports=reports)
    atomic_json(out/'summary.json',clean(summary));np.savez_compressed(out/'forward_curves.npz',grid=grid,curves=forward,target=target,profile_beta=candidates,profile=np.array(profile))
    atomic_json(out/'analysis_provenance.json',dict(source_sha256=checksum(Path(__file__)),members=member_hashes))
    model=dict(schema_version=1,kind='transport_only_observation_calibrated_motion',status=summary['adoption'],
        shape=[250,250],pixel_size_km=1.,beta=fit['beta'],compatible_beta_range=summary['compatible_beta_range'],
        compatible_beta_intervals=intervals,
        mean_velocity_m_s=c['base']['motion']['mean_velocity_m_s'],stdev_velocity_m_s=c['base']['motion']['stdev_velocity_m_s'],
        generator_source=str(out/'stochastic_event_frozen.py'),generator_sha256=c['base']['generator_sha256'],
        condition='Transport-only; fresh selected-environment rain; fixed LK; apparent rainfall motion, not wind.',
        calibrated_summary_sha256=checksum(out/'summary.json'),stage2_requires_frozen_stage1=True)
    atomic_json(out/'candidate_generator.json',model)
    if summary['adoption']=='accepted':atomic_json(out/'calibrated_generator.json',model)
    elif (out/'calibrated_generator.json').exists():raise ValueError('An accepted manifest already exists; adoption cannot silently change')
    figures(out,c,summary)
    atomic_json(out/'status.json',dict(status='complete',trials=len(jobs(c)),adoption=summary['adoption']))
    print(json.dumps(clean(dict(adoption=summary['adoption'],checks=checks,beta=fit['beta'],log_rmse=fit['log_rmse'],recovery=recovery,component_sd_ratio=sd_ratio)),indent=2),flush=True)


def generate_calibrated_motion(manifest,seed,allow_candidate=False):
    """Return a known physical U/V truth draw from a frozen model manifest.

    Candidate use requires an explicit opt-in; an inverse fit alone does not
    authorise scientific adoption. Compatible-model sensitivity uses separate
    manifests rather than silently changing the fitted exponent.
    """
    m=json.loads(Path(manifest).read_text()) if isinstance(manifest,(str,Path)) else manifest
    if m['status']!='accepted' and not allow_candidate:raise ValueError('Generator is a candidate; scientific acceptance has not passed')
    if m['shape']!=[250,250] or m['kind']!='transport_only_observation_calibrated_motion':raise ValueError('Unsupported generator manifest')
    g=load_generator(Path(m['generator_source']),m['generator_sha256']);rng=np.random.default_rng(seed)
    return np.array([g.generate_power_law_gaussian_field(tuple(m['shape']),m['beta'],m['mean_velocity_m_s'][i],m['stdev_velocity_m_s'][i],rng) for i in range(2)])


def figures(out,c,s):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    h=(EDGES[:-1]+EDGES[1:])/2;target=np.array(c['target']['curve'],dtype=float)
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.4),layout='constrained')
    for curve in s['forward_curves']:axes[0].loglog(h[BINS],curve[BINS],color='.7',lw=.7)
    axes[0].fill_between(h[BINS],np.array(c['target']['q25'],dtype=float)[BINS],np.array(c['target']['q75'],dtype=float)[BINS],color='.85')
    axes[0].loglog(h[BINS],target[BINS],color='black',label='Observed median')
    axes[0].loglog(h[BINS],s['fit']['prediction'][BINS],'--',color='black',label='Fitted forward response')
    axes[0].set_xlabel('Separation (km)');axes[0].set_ylabel('Standardised $S_2(h)$');axes[0].legend(frameon=False,fontsize=7)
    with np.load(out/'forward_curves.npz') as z:axes[1].plot(z['profile_beta'],z['profile'],color='black')
    axes[1].axvline(s['fit']['beta'],color='.5',ls='--',lw=.8);axes[1].set_xlabel(r'Input $\beta$');axes[1].set_ylabel('Log-space RMSE')
    for ax in axes:ax.grid(alpha=.15)
    directory=out if c['engineering_smoke'] else ROOT/'figs';name='transport_inverse_fit'
    for ext in ['pdf','png']:fig.savefig(directory/f'{name}.{ext}',dpi=400)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(3.5,3.3),layout='constrained');x=np.array([r['input_beta'] for r in s['recovery']]);y=np.array([r['recovered_beta'] for r in s['recovery']])
    ax.plot(x,y,'o-',color='black');ax.plot([min(c['beta_grid']),max(c['beta_grid'])],[min(c['beta_grid']),max(c['beta_grid'])],':',color='.6')
    ax.set_xlabel(r'Prescribed $\beta$');ax.set_ylabel(r'Recovered $\beta$');ax.grid(alpha=.15)
    for ext in ['pdf','png']:fig.savefig(directory/f'transport_inverse_recovery.{ext}',dpi=400)
    plt.close(fig)
    for name in ['transport_inverse_fit','transport_inverse_recovery']:
        atomic_json(directory/f'{name}_provenance.json',dict(archive=str(out),summary_sha256=checksum(out/'summary.json'),analysis_sha256=checksum(Path(__file__))))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--configure',action='store_true');p.add_argument('--smoke',action='store_true');p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--workers',type=int,default=4);p.add_argument('--max-jobs',type=int);p.add_argument('--analyse-only',action='store_true');a=p.parse_args()
    if a.smoke and (not a.configure or a.archive==ARCHIVE):p.error('Smoke needs --configure and a separate archive')
    if a.workers<1 or (a.max_jobs is not None and a.max_jobs<1):p.error('Positive workers and job limit required')
    if a.configure:configure(a.archive,a.smoke)
    if a.analyse_only:analyse(a.archive)
    elif not a.prepare_only:run(a.archive,a.workers,a.max_jobs)

if __name__=='__main__':main()
