"""Conditional inverse calibration of the fixed LK q=2 observation process.

The objective compares standardised structure functions, not fitted spectral
slopes. Temporal evolution is controlled by chi30 = cadence / timescale30.
Calibration and held-out validation use disjoint independent random streams.
"""
from .provenance import ensure_writable
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from hashlib import sha256
from importlib import metadata
from io import BytesIO
from pathlib import Path
import argparse
import fcntl
import os
import inspect
import json
import shutil
import warnings

import cv2
import numpy as np
from pysteps_param.advection.sparse import extract_sparse_vectors
from .cases_io import atomic_json
from .lk_variograms import clean
from .cases_io import digest
from .spatial_structure import EDGES
from .synthetic_lk import ROOT, load_generator, structure, sample, forward_displacement

ARCHIVE = Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_inverse/q2_chi30_v1'
PILOT = Path.home()/'data/alan/psteps_advect_data/runs/synthetic_lk/window_attribution_v1'
BINS = (EDGES[:-1]>=5)&(EDGES[1:]<=100)


def conditional_loss(prediction, target, mask=BINS):
    """Equal-bin squared log discrepancies; no amplitude refit or nugget."""
    p,t=np.asarray(prediction,float)[...,mask],np.asarray(target,float)[mask]
    if not np.isfinite(p).all() or not np.isfinite(t).all() or np.any(p<=0) or np.any(t<=0):
        raise ValueError('Every objective bin must be supported, finite and positive')
    return np.mean((np.log(p)-np.log(t))**2,axis=-1)


def fit_curve(betas, forward_curves, target, mask=BINS):
    """Globally minimise a piecewise-linear log-forward-curve objective.

    Analytic minimisation in every bracket avoids assuming monotonic response
    or a single minimum. Estimates are bounded by the calibrated input grid;
    no extrapolation or per-curve amplitude rescaling is permitted.
    """
    beta=np.asarray(betas,float);curves=np.asarray(forward_curves,float);target=np.asarray(target,float)
    if beta.ndim!=1 or len(beta)<2 or np.any(np.diff(beta)<=0) or curves.shape!=(len(beta),len(target)):
        raise ValueError('Ordered beta grid and co-located forward curves required')
    losses=conditional_loss(curves,target,mask)
    logc=np.log(curves[:,mask]);logt=np.log(target[mask]);candidates=[]
    for i in range(len(beta)-1):
        direction=logc[i+1]-logc[i];denominator=np.dot(direction,direction)
        fraction=float(np.clip(np.dot(logt-logc[i],direction)/denominator,0,1)) if denominator>0 else 0.
        predicted=logc[i]+fraction*direction
        candidates.append((float(np.mean((predicted-logt)**2)),float(beta[i]+fraction*(beta[i+1]-beta[i])),i,fraction))
    loss,estimate,i,fraction=min(candidates)
    predicted=np.exp(np.log(curves[i])+fraction*(np.log(curves[i+1])-np.log(curves[i])))
    return dict(beta=estimate,loss=loss,log_rmse=float(np.sqrt(loss)),grid_losses=losses,
        bracket=[float(beta[i]),float(beta[i+1])],boundary=bool(estimate<=beta[0]+1e-6 or estimate>=beta[-1]-1e-6),
        prediction=predicted,flat_forward_response=bool(np.max(np.ptp(logc,axis=0))<1e-8))


def jobs(config):
    result=[]
    for stage,betas,n in [('calibration',config['beta_grid'],config['calibration_members']),
                          ('validation',config['validation_betas'],config['validation_members'])]:
        for label,chi in config['chi30_targets'].items():
            for beta in betas:
                for member in range(n):
                    result.append(dict(stage=stage,stratum=label,chi30=float(chi),beta=float(beta),member=member))
    return result


def job_key(job):
    return f"{job['stage']}_{job['stratum']}_b{job['beta']:.4f}_m{job['member']:03d}"


def observed_target(source, selected_id):
    meta=json.loads((source/'metadata.json').read_text())
    with np.load(source/'field_statistics.npz',allow_pickle=False) as a:
        ids=a['storm_ids'];ix=np.flatnonzero(ids==selected_id)
        if len(ix)!=1:raise ValueError('Selected storm absent from observed cache')
        use=a['storm_index']==ix[0]
        data=a['standardised'][use,0,:,0,:]  # accepted, component, isotropic
        good=np.isfinite(data);counts=good.sum(0)
        component=np.divide(np.nansum(data,axis=0),counts,out=np.full(counts.shape,np.nan,float),where=counts>0)
        target=2*component.mean(0)
        times=a['valid_times'][use].tolist()
    conditional_loss(target,target)
    return target,dict(source=str(source),metadata_sha256=sha256((source/'metadata.json').read_bytes()).hexdigest(),
        numerical_cache_sha256=sha256((source/'field_statistics.npz').read_bytes()).hexdigest(),
        source_lk_manifest_sha256=meta['source_manifest_sha256'],storm_id=selected_id,valid_times=times,
        eligible_component_times=counts.tolist(),weighting='equal eligible valid-time within each component/bin, then equal U/V')


def configure(archive, smoke=False, *, temporal_source):
    ensure_writable(archive)
    if archive.exists():raise ValueError('New configuration requires a new archive')
    selection=json.loads((PILOT/'selection.json').read_text());base=json.loads((PILOT/'experiment.json').read_text())
    temporal_source=Path(temporal_source).resolve()
    legacy=json.loads(temporal_source.read_text());targets=legacy['temporal_targets']['targets']
    source=Path.home()/'data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1'
    target,provenance=observed_target(source,selection['selected']['storm_id'])
    config=dict(schema_version=1,name='q2_chi30_smoke_v1' if smoke else 'q2_chi30_v1',engineering_smoke=bool(smoke),
        beta_grid=[2.2,3.4] if smoke else np.round(np.arange(2.2,3.401,.2),4).tolist(),
        calibration_members=1 if smoke else 6,validation_betas=[2.8] if smoke else [2.3,2.7,3.1],
        validation_members=1 if smoke else 4,minimum_supported_members=1 if smoke else 4,
        chi30_targets={'middle':targets['middle']} if smoke else targets,master_seed=2026112302,
        chi30_definition='chi30 = (cadence_seconds/60) / tau30_minutes; tau30 = corl_zero*(30/parent_scale_km)**ht',
        temporal_source=dict(path=str(temporal_source),sha256=sha256(temporal_source.read_bytes()).hexdigest(),
            population='208 eligible WRNZ storms; transferred controlled settings, not Sydney temporal climatology'),
        base=base,observed_target=clean(target),observed_provenance=provenance,
        objective=dict(q=2,separations_km=[5,100],weighting='equal log-bin residuals',
            standardisation='separate component means and population standard deviations before S2; equal components and eligible independent members',
            population='accepted tracks from operational31pixel/maxLevel3 extraction; no cross-setting intersection',
            interpolation='piecewise linear in log forward S2; no extrapolation, amplitude refit or nugget subtraction'),
        assumptions=dict(rain_environment='selected29AprilSydney coherent rainfall parameter vector',
            motion_amplitudes='fixed observed component means/std from pilot; sensitivity remains unresolved',
            temporal_evolution='configured cascadeAR2; no observed lag arrays reused',
            spatial_model='independent isotropic Gaussian components with shared single power-law spectrum',
            synthetic_temporal_bounds_minutes=[60,1500],database_writes=False),
        validation='Off-grid beta values and independent seed namespace; report beta bias/errors, boundary rates, full curve discrepancies; engineering smoke cannot establish recovery accuracy')
    archive.mkdir(parents=True)
    shutil.copy2(PILOT/'stochastic_event_frozen.py',archive/'stochastic_event_frozen.py')
    shutil.copy2(temporal_source,archive/'temporal_source.json')
    atomic_json(archive/'experiment.json',config)
    if not smoke:atomic_json(ROOT/'configs/experiments/lk_inverse_q2_chi30_v1.json',config)
    return config


def encode_report(report):
    """Native parameter metadata contain UTC datetimes; keep them in the audit."""
    return json.dumps(clean(report),default=str,allow_nan=False)


def generate_trial(config, job, generator):
    """Preserve the existing AR2 generator/burn-in; change beta and chi30 only."""
    cv2.setNumThreads(1)
    g=load_generator(generator,config['base']['generator_sha256']);base=config['base']
    model=g.parse_event_model(base['model'],base['domain'],base['cascade'])
    parameters=g.prepare_rain_parameters(base['rain_parameters'],model,target_x30=job['chi30'])
    actual_chi=model.scaled_cadence(parameters.corl_zero)
    if not np.isclose(actual_chi,job['chi30'],rtol=1e-12):raise ValueError('Temporal target clipped or incorrectly resolved')
    # No beta or temporal index in seeds: common streams across all candidate
    # conditions within a member. Calibration/validation namespaces never overlap.
    stream=0 if job['stage']=='calibration' else 1
    seeds=np.random.SeedSequence([config['master_seed'],stream,job['member']]).generate_state(2).tolist()
    rain_rng=np.random.default_rng(seeds[0]);motion_rng=np.random.default_rng(seeds[1])
    mu=base['motion']['mean_velocity_m_s'];sd=base['motion']['stdev_velocity_m_s']
    adv=g.AdvectionParameters(mu[0],sd[0],mu[1],sd[1],job['beta'],{'experiment':config['name']})
    u,v=g.generate_latent_advection(model,adv,motion_rng)
    factor=model.timestep_seconds/model.pixel_size_m;flow=np.stack([u,v])*factor
    band=g.filter_gaussian((model.parent_rows,model.parent_cols),model.cascade_levels)
    histories=[];current=None
    for _ in range(model.ar_order):
        current=g._new_rain_field(model,parameters,rain_rng)
        histories.insert(0,g.decomposition_fft(current,band,compute_stats=True,normalize=True))
    for _ in range(model.burn_in_timesteps):
        current,next_history=g._advance_rain(model,parameters,histories,flow,band,rain_rng)
        histories=[next_history]+histories[:model.ar_order-1]
    after,_=g._advance_rain(model,parameters,histories,flow,band,rain_rng)
    crop=(model.row_slice,model.column_slice);images=np.stack([current[crop],after[crop]])
    settings=deepcopy(base['tracking_parameters'])
    if settings['lk_kwargs']['winsize']!=[31,31] or settings['lk_kwargs']['nr_levels']!=3:raise ValueError('Operational LK control changed')
    sparse=extract_sparse_vectors(images,parameters=settings)
    accepted=~sparse.outlier_mask;xy=sparse.xy[accepted];uv=sparse.uv[accepted]/factor
    curve,counts,weights=structure(xy*model.pixel_size_m/1000,uv)
    # Reference the numerical transport map at the actual source locations;
    # no every-grid-point inversion is needed to evaluate sampled truth.
    _,backward=g.extrapolation.get_method('semilagrangian')(None,flow,1,return_displacement=True)
    offset=np.array([model.column_slice.start,model.row_slice.start])
    displacement,residual=forward_displacement(backward,xy+offset)
    transport=displacement/factor
    prescribed=sample(np.stack([u,v]),xy+offset)
    truthful=residual<1e-4
    truth_curve,_,_=structure(xy[truthful]*model.pixel_size_m/1000,transport[truthful])
    report=dict(job=job,seeds=seeds,actual_chi30=actual_chi,resolved_parameters=clean(parameters.to_dict()),
        counts=sparse.counts,war_before=float(np.mean(images[0]>=0)),
        finite_transport_truth=int(truthful.sum()),nonconverged_transport_truth=int((~truthful).sum()),
        transport_reference_rmse_m_s=float(np.sqrt(np.mean((uv[truthful]-transport[truthful])**2))) if truthful.any() else None,
        outcome='supported' if np.all(np.isfinite(curve[BINS])) else 'unsupported_bins')
    return dict(images_dbr=images.astype('f4'),prescribed_velocity=np.stack([u[crop],v[crop]]).astype('f4'),
        detected_xy=sparse.detected_xy,xy=sparse.xy,uv=sparse.uv,outlier_mask=sparse.outlier_mask,
        accepted_transport_velocity_m_s=transport,transport_truth_valid=truthful,
        accepted_prescribed_velocity_m_s=prescribed,s2=curve,pair_counts=counts,distance_weights=weights,
        sampled_truth_s2=truth_curve,report_json=np.array(encode_report(report)))


def execute_job(arguments):
    archive,config,job=arguments;archive=Path(archive);key=job_key(job);file=archive/'trials'/f'{key}.npz';record=file.with_suffix('.json')
    if file.exists() or record.exists():
        if not file.exists() or not record.exists():
            # An NPZ without its publication record is an uncommitted checkpoint:
            # regenerate deterministically; never accept it by inventing a checksum.
            if record.exists():raise ValueError(f'Published trial payload missing: {key}')
        else:
            info=json.loads(record.read_text())
            if sha256(file.read_bytes()).hexdigest()!=info['sha256'] or info['job']!=job:raise ValueError(f'Checkpoint mismatch: {key}')
            return key
    values=generate_trial(config,job,archive/'stochastic_event_frozen.py')
    temp=file.with_suffix('.tmp')
    with temp.open('wb') as h:np.savez_compressed(h,**values)
    temp.replace(file)
    atomic_json(record,dict(job=job,sha256=sha256(file.read_bytes()).hexdigest(),report=json.loads(str(values['report_json']))))
    return key


def execution_identity(archive, config):
    import pysteps_param.advection._sparse_lk as sparse
    import pysteps_param.stochastic_generator as stochastic
    from pysteps.tracking.lucaskanade import track_features
    from . import synthetic_lk
    from pysteps_param import StepsParameters
    from pysteps_param.shared_utils import calc_model_auto_cors
    sources=[Path(__file__),Path(inspect.getsourcefile(sparse)),Path(inspect.getsourcefile(stochastic)),
        Path(inspect.getsourcefile(track_features)),Path(synthetic_lk.__file__),archive/'stochastic_event_frozen.py',
        Path(inspect.getsourcefile(StepsParameters)),Path(inspect.getsourcefile(calc_model_auto_cors))]
    hashes={str(f.resolve()):sha256(f.read_bytes()).hexdigest() for f in sources}
    packages={p:metadata.version(p) for p in ['numpy','scipy','pysteps','pysteps-param','opencv-python']}
    identity=dict(config_sha256=digest(config),source_sha256=hashes,packages=packages)
    file=archive/'execution.json'
    if file.exists() and json.loads(file.read_text())!=identity:raise ValueError('Execution identity changed; use new archive')
    atomic_json(file,identity)
    snapshots=archive/'source';snapshots.mkdir(exist_ok=True)
    for i,f in enumerate(sources):shutil.copy2(f,snapshots/f'{i:02d}_{f.name}')


def run(archive,workers=2,max_jobs=None):
    # File existence is not a lock: flock releases automatically on interruption,
    # allowing restart without deleting files or launching duplicate coordinators.
    ensure_writable(archive)
    with (archive/'.coordinator.lock').open('a+') as guard:
        try:
            fcntl.flock(guard.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('Another coordinator is using this archive') from exc
        try:
            return _run(archive,workers,max_jobs)
        except Exception as exc:
            atomic_json(archive/'status.json',dict(status='failed',error=str(exc),pid=os.getpid()))
            raise


def _run(archive,workers=2,max_jobs=None):
    config=json.loads((archive/'experiment.json').read_text());execution_identity(archive,config)
    (archive/'trials').mkdir(exist_ok=True)
    inventory=jobs(config);todo=inventory if max_jobs is None else inventory[:max_jobs]
    atomic_json(archive/'status.json',dict(status='running',expected=len(inventory),requested_this_invocation=len(todo),pid=os.getpid()))
    arguments=[(str(archive),config,j) for j in todo]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(execute_job,arg) for arg in arguments]
        try:
            for n,future in enumerate(as_completed(futures),1):
                key=future.result()
                print(f'{n}/{len(todo)} trial checked: {key}',flush=True)
                completed=sum((archive/'trials'/f'{job_key(j)}.json').exists() for j in inventory)
                atomic_json(archive/'status.json',dict(status='running',completed=completed,expected=len(inventory),
                    checked_this_invocation=n,pid=os.getpid()))
        except BaseException:
            for future in futures:future.cancel()
            raise
    completed=sum((archive/'trials'/f'{job_key(j)}.json').exists() for j in inventory)
    if completed<len(inventory):
        atomic_json(archive/'status.json',dict(status='partial',completed=completed,expected=len(inventory)))
        print(f'Partial checkpoint: {completed}/{len(inventory)}; inverse fitting withheld',flush=True)
        return
    summary=summarise(archive,config,inventory)
    atomic_json(archive/'status.json',dict(status='complete',completed=completed,expected=len(inventory),engineering_smoke=config['engineering_smoke']))
    print(json.dumps(clean(summary['conditional_fits']),indent=2),flush=True)


def ensemble_mean(curves, minimum):
    curves=np.asarray(curves,float);counts=np.isfinite(curves).sum(0)
    sums=np.nansum(curves,axis=0)
    mean=np.divide(sums,counts,out=np.full(counts.shape,np.nan),where=counts>=minimum)
    if np.any(~np.isfinite(mean[BINS])):raise ValueError('Insufficient member support in fixed objective bins; no inverse estimate')
    return mean,counts


def summarise(archive,config,inventory):
    ensure_writable(archive)
    records={};means={};counts={};profiles=[];validation=[];bootstrap=[]
    for j in inventory:
        key=job_key(j);path=archive/'trials'/f'{key}.npz';meta=json.loads(path.with_suffix('.json').read_text())
        if meta['job']!=j or sha256(path.read_bytes()).hexdigest()!=meta['sha256']:raise ValueError('Trial identity/checksum changed')
        with np.load(path,allow_pickle=False) as z:records[key]=z['s2'].copy()
    target=np.asarray(config['observed_target'],float);betas=np.asarray(config['beta_grid'])
    rng=np.random.default_rng(config['master_seed']+1701)
    for stratum,chi in config['chi30_targets'].items():
        per_beta=[]
        for beta in betas:
            group=[j for j in inventory if j['stage']=='calibration' and j['stratum']==stratum and j['beta']==beta]
            samples=np.array([records[job_key(j)] for j in group]);per_beta.append(samples)
        mean_and_count=[ensemble_mean(a,config['minimum_supported_members']) for a in per_beta]
        forward=np.array([a[0] for a in mean_and_count]);means[stratum]=forward
        counts[stratum]=[a[1] for a in mean_and_count]
        fit=fit_curve(betas,forward,target);profiles.append(dict(stratum=stratum,chi30=chi,fit=fit))
        # Preserve member pairing across beta when resampling forward calibration.
        estimates=[]
        if config['calibration_members']>=2:
            for _ in range(500):
                draw=rng.integers(0,config['calibration_members'],config['calibration_members'])
                try:
                    boot=np.array([ensemble_mean(a[draw],1)[0] for a in per_beta])
                    estimates.append(fit_curve(betas,boot,target)['beta'])
                except ValueError:
                    # A resample can contain only unsupported members in one
                    # bin. Record it as unavailable, never redraw until success.
                    estimates.append(None)
        bootstrap.append(dict(stratum=stratum,beta_estimates=estimates,
            unavailable_resamples=sum(v is None for v in estimates),
            meaning='Monte Carlo uncertainty in forward calibration only; excludes observed sampling/model uncertainty'))
        for beta in config['validation_betas']:
            group=[j for j in inventory if j['stage']=='validation' and j['stratum']==stratum and j['beta']==beta]
            samples=[records[job_key(j)] for j in group]
            truth_target,_=ensemble_mean(samples,1)
            result=fit_curve(betas,forward,truth_target)
            validation.append(dict(stratum=stratum,chi30=chi,true_beta=beta,
                ensemble_fit=result,error=result['beta']-beta,
                member_estimates=[fit_curve(betas,forward,s)['beta'] if np.all(np.isfinite(s[BINS])) else None for s in samples]))
    summary=dict(engineering_smoke=config['engineering_smoke'],objective=config['objective'],conditional_fits=profiles,
        validation=validation,forward_eligible_members=counts,bootstrap_forward_mc=bootstrap,
        interpretation='Conditional generator parameters compatible with accepted LK q2 structure; not recovered individual motion fields or wind statistics. Different chi30 fits are alternatives, not a Sydney temporal estimate.')
    np.savez_compressed(archive/'forward_curves.npz',betas=betas,**{f'{k}_curves':v for k,v in means.items()},target=target)
    atomic_json(archive/'summary.json',clean(summary))
    figures(archive,config,means,profiles,target)
    return summary


def figures(archive,config,means,profiles,target):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    n=len(profiles);fig,axes=plt.subplots(2,n,figsize=(max(3.5,3.1*n),5.7),squeeze=False,layout='constrained')
    h=(EDGES[:-1]+EDGES[1:])/2;shade=np.linspace(.15,.8,len(config['beta_grid']))
    for c,p in enumerate(profiles):
        label=p['stratum'];ax=axes[0,c];lower=axes[1,c]
        for beta,curve,grey in zip(config['beta_grid'],means[label],shade):ax.loglog(h[BINS],curve[BINS],color=str(grey),lw=.8,label=f'{beta:g}')
        ax.loglog(h[BINS],target[BINS],color='black',lw=2,label='Observed')
        ax.loglog(h[BINS],p['fit']['prediction'][BINS],color='black',ls='--',lw=1.2,label='Inverse fit')
        ax.set_title(r'$\chi_{30}=$'+f'{p["chi30"]:.3f}');ax.set_xlim(5,100)
        dense_beta=np.linspace(config['beta_grid'][0],config['beta_grid'][-1],201)
        log_forward=np.log(means[label][:,BINS])
        interpolated=np.column_stack([np.interp(dense_beta,config['beta_grid'],log_forward[:,b]) for b in range(log_forward.shape[1])])
        dense_loss=np.mean((interpolated-np.log(target[BINS]))**2,axis=1)
        lower.plot(dense_beta,dense_loss,color='black')
        lower.plot(config['beta_grid'],p['fit']['grid_losses'],'o',color='black',ms=3)
        lower.axvline(p['fit']['beta'],color='.5',ls='--');lower.set_xlabel(r'Prescribed $\beta$')
        ax.grid(alpha=.15);lower.grid(alpha=.15)
    axes[0,0].set_ylabel('Standardised $S_2(h)$');axes[1,0].set_ylabel('Mean squared log discrepancy')
    axes[0,0].legend(frameon=False,fontsize=7,ncol=2)
    # Engineering smoke outputs stay in their archive, separate from paper figures.
    directory=archive if config['engineering_smoke'] else ROOT/'figs';name='lk_inverse_q2_chi30'
    for ext in ['pdf','png']:fig.savefig(directory/f'{name}.{ext}',dpi=400)
    plt.close(fig)
    (directory/f'{name}_caption.txt').write_text(
        'Conditional inverse calibration of fixed Lucas–Kanade apparent rainfall motion. Top: accepted-track, component-wise standardised q=2 structure functions for prescribed single-power-law motion exponents (thin grey curves), selected29April2025 observed storm (black), and the minimum-discrepancy interpolated forward curve (dashed). Columns condition on cadence divided by the configured Lagrangian timescale at30km. These temporal targets are transferred experimental settings from the earlier WRNZ work, not Sydney temporal estimates. Bottom: equal-bin mean squared log discrepancies over5–100km, with the selected input exponent marked. No amplitude refit or extrapolation is used. Independent realisations define forward means; paired seeds are retained across beta and temporal conditions. Operational31pixel/maxLevel3 LK settings remain fixed; input components are independent isotropic Gaussian fields. The inference is conditional on the rainfall generator, temporal law and fixed physical motion amplitudes. Held-out off-grid inputs and independent seed streams evaluate recovery separately. A fitted beta is an effective generator parameter, not a directly recovered wind or individual motion spectrum. Engineering smoke configurations contain too few realisations to support scientific recovery claims.\n')
    atomic_json(directory/f'{name}_provenance.json',dict(archive=str(archive),execution=json.loads((archive/'execution.json').read_text()),
        summary_sha256=sha256((archive/'summary.json').read_bytes()).hexdigest(),engineering_smoke=config['engineering_smoke'],
        figure_function_sha256=sha256(inspect.getsource(figures).encode()).hexdigest()))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--configure',action='store_true');p.add_argument('--smoke',action='store_true')
    p.add_argument('--prepare-only',action='store_true');p.add_argument('--workers',type=int,default=2)
    p.add_argument('--max-jobs',type=int)
    p.add_argument('--temporal-source',type=Path,help='Explicit legacy temporal-target specification for new configuration')
    args=p.parse_args()
    if args.workers<1 or (args.max_jobs is not None and args.max_jobs<1):p.error('Positive workers/job limit required')
    if args.smoke and (not args.configure or args.archive==ARCHIVE):p.error('Smoke requires --configure and a separate --archive')
    if args.configure:
        if args.temporal_source is None:p.error('--configure requires --temporal-source')
        configure(args.archive,args.smoke,temporal_source=args.temporal_source)
    if not args.prepare_only:run(args.archive,args.workers,args.max_jobs)

if __name__=='__main__':main()
