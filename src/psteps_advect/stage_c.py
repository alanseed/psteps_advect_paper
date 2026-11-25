"""Frozen Gaussian-response controls and a conditional apparent-motion pilot."""
import argparse
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.optimize import lsq_linear
from scipy.linalg import cho_solve
from scipy.special import ndtr
from .cases_io import atomic_json
from .lk_variograms import clean
from .provenance import ROOT,ensure_writable
from .transport_inverse import checksum
from .response_filters import gaussian_response,disk_response,pair_indices,semivariance,FIT_BINS
from .spatial_structure import EDGES
from .conditional_motion import (prior_power,noise_power,draw_field,covariance_at,
    integer_points,GaussianConditioner)

RUNS=Path.home()/'data/alan/psteps_advect_data/runs'
SOURCE=RUNS/'paper/lk_response/joint_response_v2'
DEFAULT_ARCHIVE=RUNS/'paper/lk_response/stage_c_gaussian_v1'
SHAPE=(250,250)
BETAS=[2.3,2.7,3.1]
TRUE_WIDTHS=[6.,8.,10.]
FIT_WIDTHS=[4.,6.,8.,10.,12.,16.]
SCENARIOS=['near_noiseless','independent','correlated','contaminated','dependent']
METHODS=['fixed_independent','fixed_correlated','fixed_robust','matched_reference']
SEED=2026112408
RHO=-.3
ENSEMBLE=32
NUMERICAL_FRACTION=1e-8


def stream(*namespace):
    return np.random.default_rng(np.random.SeedSequence([SEED,*map(int,namespace)]))


def specification():
    old=json.loads((RUNS/'lk_inverse/transport_only_v1/experiment.json').read_text())
    return dict(stage='C',seed=SEED,shape=SHAPE,pixel_km=1,candidate_sigma_km=8.,candidate_gain=1.,
        prior_beta=2.7,betas=BETAS,true_widths=TRUE_WIDTHS,fit_widths=FIT_WIDTHS,
        circular_sensitivity_radius_km=15.,scenarios=SCENARIOS,methods=METHODS,
        motion=old['base']['motion'],members_per_cohort=32,probes=256,ensemble=ENSEMBLE,
        dependent_rho=RHO,numerical_variance_fraction=NUMERICAL_FRACTION,
        minimum_vectors=20,minimum_pairs=30,minimum_members=24,huber_threshold_m_s=1.,
        robust_joint_loo_threshold=4.,tail_standardised_threshold=6.,
        source=str(SOURCE),source_bank_sha256=checksum(SOURCE/'bank.npz'),
        source_freeze_sha256=checksum(SOURCE/'model_freeze.json'),
        field_generator='Gaussian Fourier draws with expected ensemble SD; no realization renormalization',
        split='New disjoint development/test namespaces; original support schedules, no geometry redraw',
        source_hashes={name:checksum(ROOT/'src/psteps_advect'/name) for name in ('stage_c.py','conditional_motion.py','response_filters.py')},
        scope='Controlled effective observation model, no fresh LK/rainfall evolution; known mean/variance; geometry decoupled from new truth; one rainfall-environment support source.')


def calibrate_noise(bank,archive):
    """Development descriptors only; no claim of unique LK noise identification."""
    indices=np.flatnonzero((bank['cohort']==0)&(bank['support']>=20));residuals=[];scales=[]
    for i in indices:
        lo,hi=bank['offsets'][i:i+2]
        # Stage B analytic column 3 = sigma 8, unit amplitude, centred truth.
        r=bank['lk'][lo:hi]-(bank['means'][i]+bank['analytic'][lo:hi,:,3])
        residuals.append(r);scales.append(1.4826022185*np.median(abs(r-np.median(r,axis=0)),axis=0))
    robust_sd=np.median(scales,axis=0);curves=[];geometries=[];tail=[];weights=[];tail_fractions=[]
    for i,r in zip(indices,residuals):
        lo,hi=bank['offsets'][i:i+2];g=pair_indices(bank['xy'][lo:hi]);geometries.append(g)
        clipped=np.clip((r-np.median(r,axis=0))/robust_sd,-3,3)
        curves.append(semivariance(clipped,g)[0])
        bad=np.linalg.norm(r/robust_sd,axis=1)>6
        tail_fractions.append(bad.mean());tail.append(r[bad]);weights.append(np.full(bad.sum(),1/(len(indices)*len(r))))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning);target=np.nanmedian(curves,axis=(0,1))
    fits=[]
    for length in (4.,8.,16.,32.):
        model_curves=[]
        for i,g in zip(indices,geometries):
            lo,hi=bank['offsets'][i:i+2];a,b,bins=g
            dist=np.linalg.norm(bank['xy'][lo:hi][a]-bank['xy'][lo:hi][b],axis=1)
            count=np.bincount(bins,minlength=len(EDGES)-1)
            sums=np.bincount(bins,weights=1-np.exp(-dist**2/(2*length**2)),minlength=len(count))
            model_curves.append(np.divide(sums,count,out=np.full_like(sums,np.nan),where=count>=30))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning);shape=np.nanmedian(model_curves,axis=0)
        good=FIT_BINS&np.isfinite(target)&np.isfinite(shape)
        fit=lsq_linear(np.column_stack([np.ones(good.sum()),shape[good]]),target[good],bounds=(0,4))
        score=float(np.mean((fit.fun)**2));fits.append(dict(length_km=length,nugget=fit.x[0],correlated=fit.x[1],score=score))
    chosen=min(fits,key=lambda r:(r['score'],r['length_km']));amplitude=chosen['nugget']+chosen['correlated']
    if amplitude<=0:raise ValueError('Unresolved residual descriptor variance')
    sd=robust_sd*np.sqrt(amplitude);fraction=chosen['correlated']/amplitude
    tails=np.concatenate(tail);tail_weights=np.concatenate(weights)
    if len(tails)==0:raise ValueError('No development tail pool; inspect contamination design')
    tail_weights/=tail_weights.sum()
    np.savez_compressed(archive/'residual_tail_pool.npz',vectors=tails,weights=tail_weights)
    result=dict(component_mad_sd_m_s=robust_sd,component_descriptor_sd_m_s=sd,
        correlated_fraction=fraction,length_km=chosen['length_km'],candidates=fits,
        tail_probability=float(np.mean(tail_fractions)),tail_pool_size=len(tails),
        residual_bias_median_field_component=np.median([np.median(r,axis=0) for r in residuals],axis=0),
        descriptor_target=target,
        interpretation='Equal-development-field robust descriptors from Gaussian8/unit-gain residuals. Clipping is only for descriptor fitting; control/test evaluations are untrimmed. These are stress-test parameters, not a uniquely identified observation-noise model.')
    atomic_json(archive/'residual_descriptor.json',clean(result));return result,tails,tail_weights


def control_arrays(record,bank,config,descriptor,tails,tail_weights):
    i=record;cohort=int(bank['cohort'][i]);member=int(bank['member'][i]);bi=BETAS.index(float(bank['beta'][i]))
    lo,hi=bank['offsets'][i:i+2];xy=integer_points(bank['xy'][lo:hi],SHAPE);n=len(xy)
    if n<20:return dict(supported=np.array(False),n=np.array(n))
    means=np.array(config['motion']['mean_velocity_m_s']);sds=np.array(config['motion']['stdev_velocity_m_s'])
    fields=[];powers=[]
    for c in (0,1):
        p=prior_power(SHAPE,BETAS[bi],sds[c]);powers.append(p)
        fields.append(means[c]+draw_field(p,stream(1,cohort,member,c)))
    fields=np.array(fields);powers=np.array(powers)
    hs=np.array([gaussian_response(SHAPE,w) for w in FIT_WIDTHS]+[disk_response(SHAPE,15.)])
    filtered=np.fft.ifft2(np.fft.fft2(fields-means[:,None,None])[:,None]*hs[None]).real
    candidate_samples=filtered[:,:,xy[:,1],xy[:,0]].transpose(2,0,1)+means[None,:,None]
    observations=np.empty((3,5,n,2));contamination=np.zeros((3,5,n),bool)
    noise_correlated=[];noise_independent=[]
    for c in (0,1):
        sd=descriptor['component_descriptor_sd_m_s'][c]
        q=noise_power(SHAPE,sd,descriptor['correlated_fraction'],descriptor['length_km'])
        noise_correlated.append(draw_field(q,stream(2,cohort,member,c))[xy[:,1],xy[:,0]])
        noise_independent.append(stream(3,cohort,member,c).normal(0,sd,n))
    eta=np.array(noise_correlated).T;iid=np.array(noise_independent).T
    numerical=stream(4,cohort,member).normal(size=(n,2))*sds*np.sqrt(NUMERICAL_FRACTION)
    bad=stream(5,cohort,member).random(n)<descriptor['tail_probability']
    jumps=tails[stream(6,cohort,member).choice(len(tails),size=n,p=tail_weights)]
    point_truth=fields[:,xy[:,1],xy[:,0]].T
    for wi,width in enumerate(TRUE_WIDTHS):
        source=FIT_WIDTHS.index(width);signal=candidate_samples[:,:,source];h=hs[source]
        distortion=signal-point_truth
        dependence=np.array([RHO*descriptor['component_descriptor_sd_m_s'][c]/np.sqrt(np.mean(powers[c]*(h-1)**2)) for c in (0,1)])
        observations[wi,0]=signal+numerical
        observations[wi,1]=signal+iid+numerical
        observations[wi,2]=signal+eta+numerical
        contaminated=eta.copy();contaminated[bad]=jumps[bad]
        observations[wi,3]=signal+contaminated+numerical;contamination[wi,3]=bad
        observations[wi,4]=signal+dependence*distortion+np.sqrt(1-RHO**2)*eta+numerical
    return dict(supported=np.array(True),n=np.array(n),truth=fields,xy=xy,
        candidate_samples=candidate_samples,observed=observations,contamination=contamination)


def prepare_controls(bank,config,descriptor,tails,weights,archive,resume):
    folder=archive/'controls';folder.mkdir(exist_ok=True);manifest=[]
    for i in range(len(bank['support'])):
        name=f'c{bank["cohort"][i]}_m{bank["member"][i]:03d}_b{bank["beta"][i]:.1f}'
        payload=folder/(name+'.npz');meta=folder/(name+'.json')
        if resume and meta.exists():
            row=json.loads(meta.read_text())
            if checksum(payload)!=row['sha256']:raise ValueError('Changed Stage C checkpoint')
        else:
            arrays=control_arrays(i,bank,config,descriptor,tails,weights)
            np.savez_compressed(payload,**arrays)
            row=dict(index=i,cohort=int(bank['cohort'][i]),member=int(bank['member'][i]),beta=float(bank['beta'][i]),
                path=str(payload),sha256=checksum(payload),supported=bool(arrays['supported']),n=int(arrays['n']))
            atomic_json(meta,row)
        manifest.append(row)
        if (i+1)%24==0:print(f'Stage C controls: {i+1}/{len(bank["support"])}',flush=True)
    atomic_json(archive/'control_manifest.json',manifest);return manifest


def identify(manifest,archive):
    risks=np.full((2,32,3,3,5,7,2),np.nan)
    for row in manifest:
        if not row['supported']:continue
        with np.load(row['path']) as z:
            for wi in range(3):
                for si in range(5):
                    errors=z['observed'][wi,si,:,:,None]-z['candidate_samples']
                    ordinary=np.mean(errors**2,axis=(0,1));a=abs(errors)
                    huber=np.mean(np.where(a<=1,.5*a*a,a-.5),axis=(0,1))
                    risks[row['cohort'],row['member'],BETAS.index(row['beta']),wi,si,:,0]=ordinary
                    risks[row['cohort'],row['member'],BETAS.index(row['beta']),wi,si,:,1]=huber
    np.savez_compressed(archive/'identification_risks.npz',risks=risks)
    rows=[];rng=stream(7)
    for wi,width in enumerate(TRUE_WIDTHS):
        for si,scenario in enumerate(SCENARIOS):
            for li,loss in enumerate(('ordinary','huber')):
                scores=np.nanmean(risks[0,:,:,wi,si,:6,li],axis=(0,1));best=int(np.argmin(scores))
                boot=[]
                for _ in range(128):
                    draw=rng.integers(0,32,32)
                    boot.append(int(np.argmin(np.nanmean(risks[0,draw,:,wi,si,:6,li],axis=(0,1)))))
                rows.append(dict(true_sigma_km=width,scenario=scenario,loss=loss,selected_sigma_km=FIT_WIDTHS[best],
                    bootstrap_selection_counts=np.bincount(boot,minlength=6),development_scores=scores))
    atomic_json(archive/'identification_freeze.json',clean(dict(rows=rows,cohort_used=0,candidate_sigma_km=8.,candidate_gain=1.)))
    for row in rows:
        wi=TRUE_WIDTHS.index(row['true_sigma_km']);si=SCENARIOS.index(row['scenario']);best=FIT_WIDTHS.index(row['selected_sigma_km'])
        row.update(test_mse_selected=float(np.nanmean(risks[1,:,:,wi,si,best,0])),
            test_mse_fixed8=float(np.nanmean(risks[1,:,:,wi,si,2,0])),
            test_mse_disk15=float(np.nanmean(risks[1,:,:,wi,si,6,0])))
    result=dict(rows=rows,candidate_retained_sigma=8.,candidate_gain=1.,
        scope='Known-response controls; selected diagnostic widths do not update the fixed conditional candidate. Grid-aligned input widths; empirical descriptor and tail law known only from development.')
    atomic_json(archive/'identification.json',clean(result));return result


def gamma_ensemble(draws,geometry):
    """Draws (member, component, probe), physical semivariance, ordinary pairs."""
    i,j,bins=geometry;count=np.bincount(bins,minlength=len(EDGES)-1);nb=len(count)
    increments=draws[:,:,j]-draws[:,:,i];rows=draws.shape[0]*draws.shape[1]
    labels=bins[None,:]+nb*np.arange(rows)[:,None]
    sums=np.bincount(labels.ravel(),weights=(increments.reshape(rows,-1)**2/2).ravel(),minlength=rows*nb).reshape(rows,nb)
    result=np.divide(sums,count,out=np.full_like(sums,np.nan),where=count>=30)
    return result.reshape(draws.shape[:2]+(nb,))


def posterior_metrics(models,observed,truth,geometry,rng):
    means=np.array([m.posterior_mean(observed[:,c]) for c,m in enumerate(models)])
    variance=np.array([np.maximum(np.diag(m.posterior_covariance),1e-15) for m in models])
    error=means-truth;sd=np.sqrt(variance);z=error/sd
    crps=sd*(z*(2*ndtr(z)-1)+2*np.exp(-z*z/2)/np.sqrt(2*np.pi)-1/np.sqrt(np.pi))
    joint=np.mean([error[c]@cho_solve(m.posterior_factor,error[c])/len(error[c]) for c,m in enumerate(models)])
    draws=np.array([m.probe_draws(observed[:,c],rng,ENSEMBLE) for c,m in enumerate(models)]).transpose(1,0,2)
    curves=gamma_ensemble(draws,geometry);actual=gamma_ensemble(truth[None],geometry)[0]
    # Second through second-last order statistics have exact rank coverage
    # (31-2)/(32+1) = 29/33 for an independent continuous conditional truth.
    ordered=np.sort(curves,axis=0);low=ordered[1];high=ordered[-2]
    covered=(actual>=low)&(actual<=high);covered=np.where(np.isfinite(actual),covered.astype(float),np.nan)
    return dict(rmse=float(np.sqrt(np.mean(error**2))),bias=np.mean(error,axis=1),
        coverage95=float(np.mean(abs(z)<=1.95996398454)),crps=float(np.mean(crps)),
        joint_quadratic=float(joint),mean_posterior_sd=float(np.mean(sd)),
        true_gamma=actual,expected_gamma=np.mean(curves,axis=0),gamma_coverage=covered,
        maximum_factor_jitter=max(max(m.jitter,m.posterior_jitter) for m in models))


def construct_models(xy,probes,config,descriptor,beta,width,scenario,observed):
    means=config['motion']['mean_velocity_m_s'];sds=config['motion']['stdev_velocity_m_s']
    corr_kernel=np.fft.ifft2(noise_power(SHAPE,1.,1.,descriptor['length_km'])).real
    corr=covariance_at(corr_kernel,xy,xy);identity=np.eye(len(xy));all_models={}
    h_candidate=gaussian_response(SHAPE,8.);h_true=gaussian_response(SHAPE,width)
    for method in ('fixed_independent','fixed_correlated','matched_reference'):
        models=[]
        for c in (0,1):
            sd=sds[c];sr=descriptor['component_descriptor_sd_m_s'][c]
            p=prior_power(SHAPE,beta if method=='matched_reference' else 2.7,sd)
            h=h_true if method=='matched_reference' else h_candidate
            if scenario=='near_noiseless':r=np.zeros_like(identity)
            elif method=='fixed_independent' or (method=='matched_reference' and scenario=='independent'):r=sr**2*identity
            else:r=sr**2*((1-descriptor['correlated_fraction'])*identity+descriptor['correlated_fraction']*corr)
            if method=='matched_reference' and scenario=='dependent':
                coefficient=RHO*sr/np.sqrt(np.mean(p*(h_true-1)**2))
                h=h_true+coefficient*(h_true-1)
                r=r*(1-RHO**2)
            r=r+identity*NUMERICAL_FRACTION*sd**2
            models.append(GaussianConditioner(p,h,r,xy,probes,means[c]))
        all_models[method]=models
    base=all_models['fixed_correlated']
    scores=np.array([m.loo_scores(observed[:,c]) for c,m in enumerate(base)])
    joint=np.sqrt(np.sum(scores**2,axis=0));weights=np.minimum(1.,4./np.maximum(joint,1e-12))
    robust=[]
    for c,m in enumerate(base):
        r=m.noise+np.diag(np.diag(m.noise)*(np.minimum(weights**-2,1e6)-1))
        robust.append(GaussianConditioner(m.power,m.response,r,xy,probes,m.mean))
    all_models['fixed_robust']=robust
    return all_models,joint


def conditional_cases(manifest,config,descriptor,archive,probes,resume):
    folder=archive/'conditional';folder.mkdir(exist_ok=True);rows=[];geometry=pair_indices(probes)
    for record in manifest:
        if record['cohort']!=1 or not record['supported']:continue
        with np.load(record['path']) as z:
            payload={k:z[k] for k in z.files}
        beta=record['beta'];member=record['member'];xy=payload['xy']
        cases=[(1,si) for si in range(5)]
        if beta==2.7:cases += [(0,2),(2,2)]
        truth=payload['truth'][:,probes[:,1],probes[:,0]]
        for wi,si in cases:
            tag=f'm{member:03d}_b{beta:.1f}_w{TRUE_WIDTHS[wi]:g}_{SCENARIOS[si]}'
            path=folder/(tag+'.json');meta=folder/(tag+'_checksum.json')
            if resume and meta.exists():
                check=json.loads(meta.read_text())
                if checksum(path)!=check['sha256'] or check['control_sha256']!=record['sha256']:raise ValueError('Changed conditional checkpoint')
                rows.append(json.loads(path.read_text()));continue
            observed=payload['observed'][wi,si]
            models,loo=construct_models(xy,probes,config,descriptor,beta,TRUE_WIDTHS[wi],SCENARIOS[si],observed)
            labels=payload['contamination'][wi,si];flags=loo>4
            row=dict(member=member,beta=beta,true_sigma=TRUE_WIDTHS[wi],scenario=SCENARIOS[si],support=len(xy),
                n_contaminated=int(labels.sum()),n_flagged=int(flags.sum()),true_positive=int((labels&flags).sum()),
                false_positive=int((~labels&flags).sum()),uncontaminated=int((~labels).sum()),methods={})
            for method in METHODS:
                result=posterior_metrics(models[method],observed,truth,geometry,
                    stream(8,member,BETAS.index(beta),wi,si,METHODS.index(method)))
                row['methods'][method]=result
            atomic_json(path,clean(row));atomic_json(meta,dict(sha256=checksum(path),control_sha256=record['sha256']))
            rows.append(clean(row))
            if member==5 and beta==2.7 and wi==1 and si in (2,3):
                arrays=dict(truth=payload['truth'],xy=xy,observed=observed,probes=probes)
                for method in ('fixed_correlated','fixed_robust'):
                    arrays[method+'_mean']=np.array([m.dense_mean(observed[:,c]) for c,m in enumerate(models[method])])
                    arrays[method+'_draws']=np.array([m.dense_draws(observed[:,c],stream(9,si,METHODS.index(method),c),ENSEMBLE) for c,m in enumerate(models[method])]).transpose(1,0,2,3).astype('float32')
                np.savez_compressed(archive/f'dense_example_{SCENARIOS[si]}.npz',**arrays)
            if len(rows)%20==0:print(f'Conditional pilot: {len(rows)}/459 contexts',flush=True)
    atomic_json(archive/'conditional_results.json',clean(rows));return rows


def summarize_conditional(rows,archive):
    result=[];rng=stream(10)
    for beta in BETAS:
        for scenario in SCENARIOS:
            chosen=[r for r in rows if r['beta']==beta and r['scenario']==scenario and r['true_sigma']==8.]
            for method in METHODS:
                fields=[r['methods'][method] for r in chosen]
                summary=dict(beta=beta,scenario=scenario,method=method,n=len(fields))
                for metric in ('rmse','coverage95','crps','joint_quadratic','mean_posterior_sd'):
                    values=np.array([f[metric] for f in fields],float)
                    draws=rng.integers(0,len(values),size=(1000,len(values)))
                    summary[metric]=dict(mean=float(np.mean(values)),bootstrap95=np.percentile(np.mean(values[draws],axis=1),[2.5,97.5]))
                curves=np.array([f['gamma_coverage'] for f in fields],float)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore',RuntimeWarning)
                    summary['gamma_coverage_by_bin']=np.nanmean(curves,axis=(0,1))
                    summary['gamma_coverage_mean_5_100']=float(np.nanmean(curves[:,:,FIT_BINS]))
                summary['minimum_gamma_member_support']=int(np.min(np.sum(np.isfinite(curves).all(axis=1),axis=0)[FIT_BINS]))
                result.append(summary)
    sensitivity=[]
    for width in (6.,8.,10.):
        chosen=[r for r in rows if r['beta']==2.7 and r['scenario']=='correlated' and r['true_sigma']==width]
        for method in METHODS:
            sensitivity.append(dict(true_sigma=width,method=method,n=len(chosen),
                coverage95=float(np.mean([r['methods'][method]['coverage95'] for r in chosen])),
                crps=float(np.mean([r['methods'][method]['crps'] for r in chosen])),
                joint_quadratic=float(np.mean([r['methods'][method]['joint_quadratic'] for r in chosen]))))
    flags=[]
    for scenario in SCENARIOS:
        chosen=[r for r in rows if r['scenario']==scenario and r['true_sigma']==8.]
        true=sum(r['true_positive'] for r in chosen);bad=sum(r['n_contaminated'] for r in chosen)
        fp=sum(r['false_positive'] for r in chosen);good=sum(r['uncontaminated'] for r in chosen)
        flags.append(dict(scenario=scenario,n_flagged=sum(r['n_flagged'] for r in chosen),contaminated=bad,
            true_positive=true,false_positive=fp,detection_fraction=true/bad if bad else None,
            false_positive_fraction=fp/good if good else None,
            note='Pooled counts for exploratory flags; uncertainty and classification transfer are not validated.'))
    summary=dict(conditional=result,width_sensitivity=sensitivity,flags=flags,contexts=len(rows),
        structure_interval_expected_coverage=29/33,
        scope='Controlled Gaussian priors and observation geometries, not LK/environmental validation. Fixed methods assume beta2.7; matched_reference uses known control prior/operator and is still Gaussian-misspecified for contamination.')
    atomic_json(archive/'summary.json',clean(summary));return summary


def figures(identification,summary,rows,archive):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    folder=ROOT/'figs';folder.mkdir(exist_ok=True)
    def save(fig,name,caption):
        for ext in ('pdf','png'):fig.savefig(folder/f'{name}.{ext}',dpi=400,bbox_inches='tight')
        (folder/f'{name}_caption.txt').write_text(caption+'\n')
        atomic_json(folder/f'{name}_provenance.json',dict(archive=str(archive),
            summary_sha256=checksum(archive/'summary.json'),identification_sha256=checksum(archive/'identification.json'),
            source_sha256=checksum(Path(__file__))))
        plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.4),sharey=True)
    styles=['-','--',':','-.',(0,(3,1,1,1,1,1))]
    for li,loss in enumerate(('ordinary','huber')):
        for si,scenario in enumerate(SCENARIOS):
            selected=[next(r for r in identification['rows'] if r['loss']==loss and r['scenario']==scenario and r['true_sigma_km']==w)['selected_sigma_km'] for w in TRUE_WIDTHS]
            axs[li].plot(TRUE_WIDTHS,selected,ls=styles[si],marker='o',ms=3,color=str(.1+si*.13),label=scenario.replace('_',' '))
        axs[li].plot([6,10],[6,10],color='0.8',lw=4,zorder=0)
        axs[li].set(xlabel='True sigma (km)',title=loss.capitalize(),xticks=TRUE_WIDTHS,yticks=FIT_WIDTHS)
    axs[0].set_ylabel('Selected sigma (km)');axs[1].legend(frameon=False,fontsize=7,loc='best');fig.tight_layout()
    save(fig,'lk_stage_c_width','Known-response identification using new development Gaussian fields on archived sparse geometries. Selected unit-gain Gaussian sigma minimizes equal-field/component/beta ordinary squared or Huber (1 m/s) loss over the frozen width grid. Grey diagonal marks correct grid-aligned selection. The nominated 8-km conditional candidate is not changed by these diagnostic selections. Residual cases use development-derived ordinary scale/covariance and an empirical joint tail pool; dependent residuals have declared rho=-0.3 with smoothing distortion. Width-selection bootstrap counts and independent test errors are archived. These controls do not establish continuous-width precision, new LK performance or environmental transfer.')
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.5));markers=['o','s','^','d'];short=['Independent','Correlated','Robust','Matched reference']
    for mi,method in enumerate(METHODS):
        chosen=[next(r for r in summary['conditional'] if r['beta']==2.7 and r['scenario']==s and r['method']==method) for s in SCENARIOS]
        for ai,metric in enumerate(('coverage95','crps')):
            values=np.array([r[metric]['mean'] for r in chosen]);limits=np.array([r[metric]['bootstrap95'] for r in chosen])
            axs[ai].errorbar(np.arange(5)+(mi-1.5)*.12,values,yerr=np.maximum(np.stack([values-limits[:,0],limits[:,1]-values]),0),
                ls='none',marker=markers[mi],ms=4,color=str(.08+mi*.2),capsize=2,label=short[mi])
    axs[0].axhline(.95,color='0.7',ls='--');axs[0].set_ylabel('95% marginal coverage');axs[1].set_ylabel('Gaussian CRPS (m/s)')
    for ax in axs:ax.set_xticks(range(5),['Near zero','White','Correlated','Tails','Dependent'],rotation=30,ha='right')
    axs[1].legend(frameon=False,fontsize=7);fig.tight_layout()
    save(fig,'lk_stage_c_calibration','Conditional-field pilot at beta=2.7 and true sigma=8 km. Methods assume independent residuals, the development correlated descriptor, its one-pass robust covariance-inflation approximation, or a matched linear-Gaussian reference. Points average within each field over components and 256 fixed probes, then over 27 eligible independent test members; bars are 95% member-bootstrap intervals. Left: analytic 95% marginal coverage; right: Gaussian CRPS, lower is better. Reference knows the control prior/operator/covariance; under tails it remains a Gaussian approximation and uses no contamination labels to discard observations. The robust method uses observed leave-one-out scores, not truth. This validates controlled conditional assumptions, not an operational ensemble, inferred prior parameters, real LK or field evolution.')
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.3),sharey=True);h=(EDGES[:-1]+EDGES[1:])/2
    for ai,scenario in enumerate(('correlated','contaminated')):
        chosen=[r for r in rows if r['beta']==2.7 and r['scenario']==scenario and r['true_sigma']==8.]
        for mi,method in enumerate(METHODS):
            curves=np.array([r['methods'][method]['gamma_coverage'] for r in chosen],float)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning);cover=np.nanmean(curves,axis=(0,1))
            axs[ai].plot(h,cover,ls=styles[mi],color=str(.08+mi*.2),label=short[mi])
        axs[ai].axhline(29/33,color='0.7',lw=1);axs[ai].set(xscale='log',xlabel='Separation (km)',title='Correlated' if ai==0 else 'Contaminated',xlim=(5,100),ylim=(0,1.05))
    axs[0].set_ylabel('Structure-function interval coverage');axs[1].legend(frameon=False,fontsize=7);fig.tight_layout()
    save(fig,'lk_stage_c_structure','Conditional spatial-structure check at beta=2.7, true Gaussian sigma=8 km, for correlated and contaminated residual controls. For each field/component, compare true probe semivariograms with the second-smallest through second-largest of 32 conditional Gaussian probe-draw semivariograms. An independent continuous conditional truth has rank-interval coverage 29/33=87.9%, shown by the horizontal line; this is not a nominal 90% interval from interpolated quantiles. Curves average components and eligible independent test members, with ordinary non-wrapping probe pairs and at least 30 pairs per bin. Probes and bins are not independent replicates. The Gaussian reference is noise-law-misspecified under empirical tails. Marginal coverage alone cannot verify this spatial calibration.')
    fig,axs=plt.subplots(2,3,figsize=(7.1,4.7),sharex=True,sharey=True)
    for row,scenario in enumerate(('correlated','contaminated')):
        with np.load(archive/f'dense_example_{scenario}.npz') as z:
            for col,key in enumerate(('truth','fixed_correlated_mean','fixed_robust_mean')):
                im=axs[row,col].imshow(z[key][0],cmap='gray',origin='upper',extent=(0,250,250,0),vmin=0,vmax=9)
                if row==0:axs[row,col].set_title(['Truth','Gaussian mean','Robust mean'][col])
                if col==0:axs[row,col].set_ylabel(('Ordinary\n' if row==0 else 'Contaminated\n')+'y (km)')
                if row==1:axs[row,col].set_xlabel('x (km)')
    fig.colorbar(im,ax=axs.ravel().tolist(),fraction=.02,pad=.02,label='U (m/s)',extend='both')
    fig.subplots_adjust(wspace=.12,hspace=.2,right=.88)
    save(fig,'lk_stage_c_conditional_maps','Declared test member 5, beta=2.7, Gaussian sigma=8 km: latent U truth and conditional means from the ordinary correlated Gaussian candidate and the one-pass robust covariance-inflation sensitivity. Rows share latent truth and support; only ordinary correlated versus empirically contaminated observations change. Known prior mean/variance and candidate beta are correct in this example. Greyscale limits 0–9 m/s are shared, with saturation outside this interval; untrimmed quantitative errors are reported for all eligible members. This example was declared before evaluation and was not selected or redrawn for appearance. Dense mean calculations use the same periodic prior and observation model as the probe diagnostics.')
    with np.load(archive/'dense_example_correlated.npz') as z:
        fig,axs=plt.subplots(1,3,figsize=(7.1,2.7),sharex=True,sharey=True)
        for j,ax in enumerate(axs):
            im=ax.imshow(z['fixed_correlated_draws'][j,0],cmap='gray',extent=(0,250,250,0),vmin=0,vmax=9)
            ax.set_xlabel('x (km)')
        axs[0].set_ylabel('y (km)');fig.colorbar(im,ax=axs.tolist(),fraction=.025,pad=.02,label='U (m/s)',extend='both')
        fig.subplots_adjust(wspace=.1,right=.88)
        save(fig,'lk_stage_c_conditional_draws','First three unselected Matheron conditional latent-U field draws for the declared correlated-noise example, member 5 beta=2.7. Draws condition on the same sparse observations and fixed Gaussian8 candidate with the correlated ordinary-noise descriptor. Shared greyscale 0–9 m/s clips values outside the interval; full fields are archived. Members represent plausible unresolved variability and are not attempts to reconstruct the particular latent fine-scale realization. Individual realizations are not renormalized to fixed variance. Dense ensembles are saved as float32 for storage; generation and numerical validation use float64.')


def run(archive,resume=False):
    ensure_writable(archive);config=clean(specification())
    if archive.exists():
        if not resume:raise FileExistsError('Use --resume for unchanged checkpoints or a new archive')
        if json.loads((archive/'experiment.json').read_text())!=config:raise ValueError('Configuration/source changed; use a new archive')
        if (archive/'status.json').exists() and json.loads((archive/'status.json').read_text()).get('complete'):
            print(f'Already complete: {archive}',flush=True);return
    else:
        archive.mkdir(parents=True);(archive/'source').mkdir()
        for name in config['source_hashes']:shutil.copy2(ROOT/'src/psteps_advect'/name,archive/'source'/name)
        shutil.copy2(ROOT/'docs/lk_stage_c_plan.md',archive/'source/lk_stage_c_plan.md')
        atomic_json(archive/'experiment.json',config)
    with np.load(SOURCE/'bank.npz',allow_pickle=False) as z:bank={k:z[k] for k in z.files}
    if (archive/'residual_descriptor.json').exists():
        descriptor=json.loads((archive/'residual_descriptor.json').read_text())
        with np.load(archive/'residual_tail_pool.npz') as z:tails=z['vectors'];weights=z['weights']
    else:descriptor,tails,weights=calibrate_noise(bank,archive)
    print('Residual descriptor:',clean({k:descriptor[k] for k in ('component_descriptor_sd_m_s','correlated_fraction','length_km','tail_probability','tail_pool_size')}),flush=True)
    manifest=prepare_controls(bank,config,descriptor,tails,weights,archive,resume)
    identification=identify(manifest,archive)
    probe_indices=stream(11).choice(np.prod(SHAPE),256,replace=False)
    probes=np.column_stack([probe_indices%SHAPE[1],probe_indices//SHAPE[1]])
    np.save(archive/'probe_xy.npy',probes)
    rows=conditional_cases(manifest,config,descriptor,archive,probes,resume)
    if len(rows)!=459:raise ValueError(f'Unexpected conditional context count: {len(rows)}')
    summary=summarize_conditional(rows,archive)
    figures(identification,summary,rows,archive)
    atomic_json(archive/'status.json',dict(complete=True,stage='C',candidate_sigma_km=8.,candidate_gain=1.,
        contexts=len(rows),summary_sha256=checksum(archive/'summary.json'),
        identification_sha256=checksum(archive/'identification.json'),field_evolution_started=False))
    print(f'Stage C complete: {archive}',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,default=DEFAULT_ARCHIVE)
    parser.add_argument('--resume',action='store_true',help='Resume checksummed checkpoints with exactly unchanged configuration and source')
    args=parser.parse_args();run(args.archive,args.resume)


if __name__=='__main__':main()
