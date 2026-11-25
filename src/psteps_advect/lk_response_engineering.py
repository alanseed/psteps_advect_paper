"""Read-only archive reuse and known-filter engineering; no scientific sweep."""
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import argparse
import json
import shutil
import warnings

import cv2
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import minimize_scalar, lsq_linear
from pysteps_param.advection.sparse import extract_sparse_vectors
from .cases_io import atomic_json
from .lk_variograms import clean
from .provenance import ROOT, ensure_writable
from .response_filters import (
    WAVELENGTHS, FIT_BINS, apply_filter, basis_fields, radial_basis,
    gaussian_response, disk_response, pair_indices, semivariance, increment_gram,
    predicted_gamma, median_conditions, fit_response, curve_score,
)
from .synthetic_lk import load_generator, sample
from .transport_inverse import seeds_for, checksum
from .transport_reference import invert_transport

RUNS = Path.home()/'data/alan/psteps_advect_data/runs'
SOURCES = [RUNS/'lk_inverse/transport_only_v1', RUNS/'lk_inverse/transport_affine_v1']
ARCHIVE = RUNS/'paper/lk_response/engineering_v2'
BAND_TRUTH = np.array([1., .95, .75, .4, .12, .02])
NOISE = [0., .1]
CONTROLS = ['band', 'gaussian', 'disk']
WIDTHS = {'gaussian':[2.,4.,8.,16.,32.], 'disk':[4.,8.,15.,24.,40.]}


def inventory():
    rows=[]; selected=[]
    for cohort, source in enumerate(SOURCES):
        config=json.loads((source/'experiment.json').read_text())
        records=[]
        for record_path in sorted((source/'trials').glob('*.json')):
            record=json.loads(record_path.read_text()); path=record_path.with_suffix('.npz')
            if checksum(path)!=record['sha256']:
                raise ValueError(f'Changed source payload: {path}')
            j=record['job']
            with np.load(path,allow_pickle=False) as z:
                report=json.loads(str(z['report_json']))
                records.append(dict(path=str(path),sha256=record['sha256'],job=j,
                    accepted=report['accepted'],war=report['war'],
                    reference_residual_pixels=report['dense_reference']['max_residual_pixels']))
            if j['stage']=='validation' and j['beta'] in [2.3,2.7,3.1]:
                selected.append(dict(path=str(path),sha256=record['sha256'],cohort=cohort,
                                     member=j['member'],beta=j['beta']))
        rows.append(dict(source=str(source),config_sha256=checksum(source/'experiment.json'),
                         summary_sha256=checksum(source/'summary.json'),records=records,
                         design=config['design'],master_seed=config['master_seed']))
    if len(selected)!=192:raise ValueError('Unexpected engineering inventory')
    return dict(archives=rows,selected=selected,total_payloads=sum(len(r['records']) for r in rows),
                selected_trials=len(selected),independent_blocks=64,
                scope='Two disjoint random cohorts, one shared rainfall-parameter environment; not environmental transfer.')


def build_bank(inv):
    gram=[];targets=[];pairs=[];meta=[];offset=[0];flat_basis=[];flat_targets=[];baseline=[]
    max_pair_error=0.;identity_error=0.;moment_error=0.;start=perf_counter()
    for index, record in enumerate(inv['selected']):
        with np.load(record['path'],allow_pickle=False) as z:
            field=z['interval_velocity'].astype(float)
            xy=z['xy'][~z['outlier_mask']].astype(float)
            lk=z['velocity_m_s'][~z['outlier_mask']].astype(float)
            original_s2=z['own_s2'][1].copy()
        mu=field.mean((1,2));sd=field.std((1,2));n=len(xy)
        identity_error=max(identity_error,float(np.max(abs(apply_filter(field,np.ones(field.shape[-2:]))-field))))
        bf=basis_fields(field)
        moment_error=max(moment_error,float(np.max(abs(bf.sum(1)+mu[:,None,None]-field))))
        bs=sample(bf.reshape(12,250,250),xy).reshape(n,2,6)/sd[None,:,None]
        geometry=pair_indices(xy);q,count=increment_gram(bs,geometry)
        target=np.full((3,2,2,len(count)),np.nan);obs=np.empty((3,2,n,2))
        rng=np.random.default_rng(np.random.SeedSequence([2026112401,record['cohort'],record['member'],int(record['beta']*100)]))
        noise=rng.normal(size=(n,2))
        responses=[np.einsum('i,iyx->yx',BAND_TRUTH,radial_basis((250,250))),
                   .9*gaussian_response((250,250),8.), .9*disk_response((250,250),15.)]
        for ci,response in enumerate(responses):
            filtered=apply_filter(field,response)
            moment_error=max(moment_error,float(np.max(abs(filtered.mean((1,2))-mu))))
            signal=(sample(filtered,xy)-mu)/sd
            for ni,level in enumerate(NOISE):
                obs[ci,ni]=signal+level*noise
                target[ci,ni],_=semivariance(obs[ci,ni],geometry)
        # Exact candidate-family widths provide an optimistic recovery control;
        # the flexible model is tested against the independently shaped kernels.
        family=[]
        for kind,widths in WIDTHS.items():
            values=[]
            for width in widths:
                response=gaussian_response((250,250),width) if kind=='gaussian' else disk_response((250,250),width)
                values.append(semivariance((sample(apply_filter(field,response),xy)-mu)/sd,geometry)[0])
            family.append(values)
        actual,_=semivariance(lk,geometry)
        if n>=20:
            expected=original_s2*lk.std(0)[:,None]**2/2
            good=np.isfinite(actual)&np.isfinite(expected)
            if good.any():max_pair_error=max(max_pair_error,float(np.max(abs(actual[good]-expected[good]))))
        gram.append(q);targets.append(target);pairs.append(count);baseline.append(family)
        flat_basis.append(bs);flat_targets.append(obs);offset.append(offset[-1]+n)
        meta.append(dict(record,n=n))
        if (index+1)%24==0:print(f'Known-filter controls: {index+1}/192',flush=True)
    return dict(gram=np.array(gram),targets=np.array(targets),pair_counts=np.array(pairs),
                family=np.array(baseline),cohort=np.array([r['cohort'] for r in meta]),
                beta=np.array([r['beta'] for r in meta]),member=np.array([r['member'] for r in meta]),
                offsets=np.array(offset),basis_samples=np.concatenate(flat_basis),
                control_samples=np.concatenate(flat_targets,axis=2)),dict(
                build_seconds=perf_counter()-start,max_identity_error=identity_error,
                max_mean_or_partition_error=moment_error,max_saved_lk_variogram_error=max_pair_error,records=meta)


def family_fit(bank,ci,ni,mask):
    labels=bank['beta'][mask]; target=median_conditions(bank['targets'][mask,ci,ni],labels)[...,FIT_BINS]
    candidates=[]
    for wi,width in enumerate(WIDTHS[CONTROLS[ci]]):
        curve=median_conditions(bank['family'][mask,ci-1,wi],labels)[...,FIT_BINS]
        def loss(gain):
            prediction=gain**2*curve+NOISE[ni]**2
            return float(np.mean((np.log(prediction)-np.log(target))**2))
        result=minimize_scalar(loss,bounds=(.01,2.),method='bounded',options={'xatol':1e-10})
        candidates.append(dict(width=width,gain=float(result.x),log_rmse=float(np.sqrt(result.fun))))
    return min(candidates,key=lambda r:r['log_rmse'])


def fit_vector_control(bank,ci,ni,fit_mask,test_mask):
    """Engineering comparison only: does paired-vector information resolve gains?

    Equal weight per supported member/component and beta; not a new LK fitting
    objective or a source of independent environmental validation.
    """
    design=[];observed=[]
    for beta in np.unique(bank['beta'][fit_mask]):
        indices=np.flatnonzero(fit_mask&(bank['beta']==beta))
        supported=[i for i in indices if bank['offsets'][i+1]-bank['offsets'][i]>=20]
        for i in supported:
            lo,hi=bank['offsets'][i:i+2];weight=1/np.sqrt(2*(hi-lo)*len(supported))
            design.append(bank['basis_samples'][lo:hi].reshape(-1,6)*weight)
            observed.append(bank['control_samples'][ci,ni,lo:hi].ravel()*weight)
    fit=lsq_linear(np.concatenate(design),np.concatenate(observed),bounds=(0.,2.),tol=1e-12)
    errors=[]
    for i in np.flatnonzero(test_mask):
        lo,hi=bank['offsets'][i:i+2]
        if hi-lo<20:continue
        errors.append(np.mean((bank['basis_samples'][lo:hi]@fit.x-bank['control_samples'][ci,ni,lo:hi])**2))
    return dict(gains=fit.x,success=bool(fit.success),
        validation_log_rmse=curve_score(bank['gram'][test_mask],bank['targets'][test_mask,ci,ni],bank['beta'][test_mask],fit.x,NOISE[ni]**2),
        median_validation_vector_rmse_truth_sd=float(np.sqrt(np.median(errors))),
        interpretation='Additional paired-vector engineering diagnostic; not the predeclared variogram objective.')


def analyse_bank(bank):
    rows=[]; fit_mask=bank['cohort']==0; test_mask=~fit_mask
    lambdas=[0.,1e-4,1e-2]
    for ci,name in enumerate(CONTROLS):
        for ni,noise in enumerate(NOISE):
            target=bank['targets'][:,ci,ni];scores=[]
            for penalty in lambdas:
                fold_scores=[]
                for fold in range(4):
                    dev=fit_mask&(bank['member']%4==fold);train=fit_mask&~dev
                    fit=fit_response(bank['gram'][train],target[train],bank['beta'][train],penalty,noise**2)
                    fold_scores.append(curve_score(bank['gram'][dev],target[dev],bank['beta'][dev],fit['gains'],noise**2))
                scores.append(dict(penalty=penalty,log_rmse=float(np.mean(fold_scores)),fold_scores=fold_scores))
            chosen=min(scores,key=lambda r:r['log_rmse'])['penalty']
            fit=fit_response(bank['gram'][fit_mask],target[fit_mask],bank['beta'][fit_mask],chosen,noise**2)
            vector_errors=[]
            for i in np.flatnonzero(test_mask):
                lo,hi=bank['offsets'][i:i+2]
                if hi==lo:continue
                predicted=bank['basis_samples'][lo:hi]@fit['gains']
                vector_errors.append(float(np.mean((predicted-bank['control_samples'][ci,ni,lo:hi])**2)))
            row=dict(control=name,noise_sd_truth_fraction=noise,penalty=chosen,cv=scores,fit=fit,
                validation_log_rmse=curve_score(bank['gram'][test_mask],target[test_mask],bank['beta'][test_mask],fit['gains'],noise**2),
                median_validation_vector_rmse_truth_sd=float(np.sqrt(np.median(vector_errors))),
                formal_condition_support={str(beta):int(np.min(np.isfinite(target[test_mask&(bank['beta']==beta)])[...,FIT_BINS].sum(0))) for beta in [2.3,2.7,3.1]})
            if ci==0:row['known_band_gains']=BAND_TRUTH;row['max_gain_error']=float(np.max(abs(fit['gains']-BAND_TRUTH)))
            else:
                row['known_family_calibration']=family_fit(bank,ci,ni,fit_mask)
                family=row['known_family_calibration']; wi=WIDTHS[name].index(family['width'])
                target_test=median_conditions(target[test_mask],bank['beta'][test_mask])[...,FIT_BINS]
                pred_test=family['gain']**2*median_conditions(bank['family'][test_mask,ci-1,wi],bank['beta'][test_mask])[...,FIT_BINS]+noise**2
                row['known_family_validation_log_rmse']=float(np.sqrt(np.mean((np.log(pred_test)-np.log(target_test))**2)))
                row['known_width']=8. if ci==1 else 15.;row['known_gain']=.9
            row['paired_vector_fit_diagnostic']=fit_vector_control(bank,ci,ni,fit_mask,test_mask)
            rows.append(row)
            print(f'{name}, noise={noise}: validation log RMSE {row["validation_log_rmse"]:.5f}',flush=True)
    return rows


def reconstruct_reference(job, support=750):
    """Deterministic engineering replay retaining float64 and a larger truth halo."""
    source=SOURCES[0];c=json.loads((source/'experiment.json').read_text());base=c['base']
    g=load_generator(source/'stochastic_event_frozen.py',base['generator_sha256'])
    model=g.parse_event_model(base['model'],base['domain'],base['cascade'])
    params=g.prepare_rain_parameters(base['rain_parameters'],model)
    seed=seeds_for(c,job);rng=np.random.default_rng(seed[1])
    motion=np.array([g.generate_power_law_gaussian_field((250,250),job['beta'],base['motion']['mean_velocity_m_s'][i],base['motion']['stdev_velocity_m_s'][i],rng) for i in range(2)])
    parent=np.pad(motion,((0,0),(375,375),(375,375)),mode='wrap');factor=.3
    initial=g._new_rain_field(model,params,np.random.default_rng(seed[0]))
    after,backward=g.extrapolation.get_method('semilagrangian')(initial,parent*factor,1,outval=-.1,return_displacement=True)
    images=np.stack([initial[375:625,375:625],after[0,375:625,375:625]])
    cv2.setNumThreads(1)
    tracked=extract_sparse_vectors(images,parameters=deepcopy(base['tracking_parameters']))
    start=(1000-support)//2
    yy,xx=np.indices((support,support));xy=np.column_stack([xx.ravel(),yy.ravel()]).astype(float)+start
    delta,audit=invert_transport(backward,xy)
    truth=delta.T.reshape(2,support,support)/factor
    return truth,images,tracked,backward,audit,c


def boundary_precision(out):
    results=[]
    for beta in [2.3,2.7,3.1]:
        job=dict(stage='validation',beta=beta,member=5)
        large,images,tracked,backward,audit,c=reconstruct_reference(job)
        centre=large[:,250:500,250:500]
        path=SOURCES[0]/'trials'/f'validation_b{beta:.4f}_m005.npz'
        with np.load(path,allow_pickle=False) as z:
            rounded=z['interval_velocity'].astype(float);xy=z['xy'];accepted=~z['outlier_mask']
            np.testing.assert_equal(images.astype('f4'),z['images_dbr'])
            np.testing.assert_equal(tracked.xy,z['xy'])
            np.testing.assert_equal(tracked.outlier_mask,z['outlier_mask'])
            np.testing.assert_equal(np.asarray(tracked.uv,float)/.3,z['velocity_m_s'])
            sparse_truth=z['truth_velocity_m_s'].copy()
            preview=extract_sparse_vectors(z['images_dbr'],parameters=deepcopy(c['base']['tracking_parameters']))
        point_rounding=np.max(abs(sample(centre,xy)-sample(rounded,xy)),initial=0.)
        interpolation=np.max(abs(sample(centre,xy)-sparse_truth),initial=0.)
        variants=[]
        for sigma in [4.,8.,16.,32.]:
            reference=gaussian_filter(large,sigma=(0,sigma,sigma),mode='reflect',truncate=6.)[:,250:500,250:500]
            periodic=apply_filter(centre,gaussian_response((250,250),sigma))
            reflected=gaussian_filter(centre,sigma=(0,sigma,sigma),mode='reflect',truncate=6.)
            border=int(np.ceil(3*sigma));interior=(xy[:,0]>=border)&(xy[:,0]<250-border)&(xy[:,1]>=border)&(xy[:,1]<250-border)&accepted
            for name,prediction in [('periodic',periodic),('reflect',reflected)]:
                difference=(prediction-reference)/centre.std((1,2))[:,None,None]
                at_points=(sample(prediction,xy)-sample(reference,xy))/centre.std((1,2))
                variants.append(dict(sigma_km=sigma,method=name,grid_rmse_truth_sd=float(np.sqrt(np.mean(difference**2))),
                    accepted_point_rmse_truth_sd=float(np.sqrt(np.mean(at_points[accepted]**2))) if accepted.any() else None,
                    interior_points=int(interior.sum()),interior_rmse_truth_sd=float(np.sqrt(np.mean(at_points[interior]**2))) if interior.any() else None))
        preview_same=bool(np.array_equal(preview.xy,tracked.xy) and np.array_equal(preview.outlier_mask,tracked.outlier_mask))
        exact_delta,_=invert_transport(backward,xy+375)
        np.testing.assert_equal(exact_delta/.3,sparse_truth)
        results.append(dict(job=job,transport_audit=audit,full_replay='exact',
            reference_support_km=750,reference_halo_km=250,gaussian_truncation_sigma=6.,
            subpixel_locations=int(np.any(abs(xy-np.rint(xy))>1e-8,axis=1).sum()),
            grid_float32_max_error_m_s=float(np.max(abs(centre-rounded))),
            sampled_rounding_max_error_m_s=float(point_rounding),grid_interpolation_vs_exact_inverse_m_s=float(interpolation),
            rounded_image_same_locations_and_masks=preview_same,
            rounded_image_velocity_max_difference_m_s=float(np.max(abs(np.asarray(preview.uv,float)/.3-np.asarray(tracked.uv,float)/.3))) if preview_same else None,
            periodic_tiling_max_error_m_s=float(np.max(abs(large-np.tile(centre,(1,3,3))))),boundary=variants))
        np.savez_compressed(out/f'precision_b{beta:.1f}.npz',interval_truth_float64=centre,larger_truth_float64=large,
                            original_images=images,xy=xy,accepted=accepted)
        print(f'Boundary/precision replay beta={beta} complete',flush=True)
    return results


def figures(out,summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,3,figsize=(7.2,2.8),layout='constrained',sharey=True)
    for ci,name in enumerate(CONTROLS):
        ax=axes[ci]
        for row in summary['recovery']:
            if row['control']!=name:continue
            ax.semilogx(WAVELENGTHS,row['fit']['gains'],'o-',color='black' if row['noise_sd_truth_fraction']==0 else '.55',
                label='No residual' if row['noise_sd_truth_fraction']==0 else 'Known 0.1-SD residual')
        known=BAND_TRUTH if name=='band' else (.9*gaussian_response((256,256),8.) if name=='gaussian' else .9*disk_response((256,256),15.))
        if name=='band':ax.semilogx(WAVELENGTHS,known,':',color='black',label='Known response')
        else:
            # Evaluate the exact discrete response at nearest axial frequencies;
            # the disk reference is directional on the finite discrete grid.
            radius=np.fft.fftfreq(256)[:129];indices=[int(np.argmin(abs(radius-1/w))) for w in WAVELENGTHS]
            ax.semilogx(WAVELENGTHS,known[0,indices],':',color='black',label='Known response')
        ax.set_title(name.capitalize());ax.set_xlabel('Wavelength (km)');ax.set_ylim(-.3,1.4);ax.grid(alpha=.12)
    axes[0].set_ylabel('Amplitude response');axes[0].legend(frameon=False,fontsize=6)
    for ext in ['pdf','png']:fig.savefig(ROOT/'figs'/f'lk_response_engineering_recovery.{ext}',dpi=400)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(7.2,2.8),layout='constrained')
    for method,style in [('periodic','-'),('reflect','--')]:
        vals=np.array([[v['grid_rmse_truth_sd'] for v in r['boundary'] if v['method']==method] for r in summary['boundary_precision']])
        axes[0].semilogy([4,8,16,32],np.median(vals,axis=0),style,color='black',label=method.capitalize())
    axes[0].set_xlabel('Gaussian width $\sigma$ (km)');axes[0].set_ylabel('Boundary RMSE / truth SD');axes[0].legend(frameon=False,fontsize=7)
    for ni,offset in [(0,-.03),(1,.03)]:
        vals=[r['validation_log_rmse'] for r in summary['recovery'] if r['noise_sd_truth_fraction']==NOISE[ni]]
        axes[1].plot(np.arange(3)+offset,vals,'o',color='black' if ni==0 else '.55',label='No residual' if ni==0 else 'Known residual')
    axes[1].set_xticks(range(3),['Band','Gaussian','Disk']);axes[1].set_ylabel('Independent-cohort log RMSE');axes[1].legend(frameon=False,fontsize=7)
    for ax in axes:ax.grid(alpha=.12)
    for ext in ['pdf','png']:fig.savefig(ROOT/'figs'/f'lk_response_engineering_checks.{ext}',dpi=400)
    plt.close(fig)
    for name in ['lk_response_engineering_recovery','lk_response_engineering_checks']:
        atomic_json(ROOT/'figs'/f'{name}_provenance.json',dict(archive=str(out),summary_sha256=checksum(out/'summary.json'),
            implementation_sha256=checksum(Path(__file__)),filter_sha256=checksum(Path(__file__).with_name('response_filters.py'))))


def run(out,analyse_only=False):
    ensure_writable(out)
    if not analyse_only:
        if out.exists():raise ValueError('Use a new engineering archive; --analyse-only reuses its bank')
        out.mkdir(parents=True);start=perf_counter()
        config=dict(scope=__doc__,sources=[str(p) for p in SOURCES],master_seed=2026112401,
            wavelengths_km=WAVELENGTHS.tolist(),controls=CONTROLS,noise_sd_fraction=NOISE,
            amplitude_bounds=[0.,2.],penalties=[0.,1e-4,1e-2],cv='Four member-block folds in first cohort; second cohort reserved for engineering transfer.',
            fitting='Equal-beta/component/bin log-median semivariance; common full-truth component SD; known residual variance included only in artificial noise controls.',
            status='engineering_only',packages_note='Uses migrated bom_cases environment; repository identities recorded separately.')
        atomic_json(out/'experiment.json',config)
        inv=inventory();atomic_json(out/'reuse_inventory.json',clean(inv))
        bank,audit=build_bank(inv);np.savez_compressed(out/'control_bank.npz',**bank);atomic_json(out/'bank_audit.json',clean(audit))
        boundary=boundary_precision(out);atomic_json(out/'boundary_precision.json',clean(boundary))
        atomic_json(out/'preparation.json',dict(seconds=perf_counter()-start,bank_sha256=checksum(out/'control_bank.npz')))
        sources=out/'source';sources.mkdir()
        for p in [Path(__file__),Path(__file__).with_name('response_filters.py')]:shutil.copy2(p,sources/p.name)
    if checksum(out/'control_bank.npz')!=json.loads((out/'preparation.json').read_text())['bank_sha256']:
        raise ValueError('Engineering bank changed')
    with np.load(out/'control_bank.npz',allow_pickle=False) as z:bank={k:z[k] for k in z.files}
    start=perf_counter();recovery=analyse_bank(bank)
    summary=dict(scope='Estimator engineering only; no fitted LK transfer function or environmental validation.',
        recovery=recovery,boundary_precision=json.loads((out/'boundary_precision.json').read_text()),
        bank_audit=json.loads((out/'bank_audit.json').read_text()),analysis_seconds=perf_counter()-start,
        engineering_support_gate='Condition-level 24-of-32 validation is reported, not waived; pooled control recoveries with failed gates are descriptive.',
        source_sha256={p.name:checksum(p) for p in [Path(__file__),Path(__file__).with_name('response_filters.py')]})
    atomic_json(out/'summary.json',clean(summary));figures(out,summary)
    atomic_json(out/'status.json',dict(status='complete',scope='engineering_only'))
    print(json.dumps(clean(dict(analysis_seconds=summary['analysis_seconds'],audit={k:v for k,v in summary['bank_audit'].items() if k!='records'})),indent=2),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--analyse-only',action='store_true');a=p.parse_args();run(a.archive,a.analyse_only)

if __name__=='__main__':main()
