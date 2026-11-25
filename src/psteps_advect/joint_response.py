"""Stage B: matched-support LK response estimation and signed error accounting.

No LK is rerun. Model choices use cohort 0 only; cohort 1 is evaluated after
writing the fitted-model freeze. Old archives and acceptance masks are immutable.
"""
import argparse
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.optimize import lsq_linear
from .cases_io import atomic_json
from .lk_variograms import clean
from .provenance import ROOT, ensure_writable
from .response_filters import (frequencies, gaussian_response, disk_response,
    pair_indices, semivariance, WAVELENGTHS, FIT_BINS)
from .spatial_structure import EDGES
from .synthetic_lk import sample
from .transport_inverse import checksum
from .filter_distortion import ENGINEERING

DEFAULT_ARCHIVE=ENGINEERING.parent/'joint_response_v2'
BASES=[WAVELENGTHS, np.array([250.,128.,64.,32.,16.,8.,4.,2.]),
       np.geomspace(250.,2.,17)]
GAUSSIAN_WIDTHS=[0.,2.,4.,8.,12.,16.,24.,32.,48.,64.]
DISK_WIDTHS=[0.,2.,4.,8.,12.,15.,24.,32.,40.,64.]
PENALTIES=[0.,.001,.01,.1]
LOSSES=['ordinary','huber']
BOOTSTRAPS=128
HUBER_DELTA=1.0  # Physical component m/s, fixed before reading target values.


def basis(shape,wavelengths):
    """Real radial amplitude partition in log frequency, excluding DC."""
    wavelengths=np.asarray(wavelengths,float)
    if np.any(np.diff(wavelengths)>=0):raise ValueError('Wavelengths must descend')
    radius=frequencies(shape);knots=np.log(1/wavelengths)
    x=np.log(np.maximum(radius,np.finfo(float).tiny))
    out=np.stack([np.interp(x,knots,np.eye(len(knots))[i]) for i in range(len(knots))])
    out[:,0,0]=0
    return out


def control_preflight(records,archive):
    """Control-only basis selection; no LK velocities or test truths used."""
    betas=sorted({r['beta'] for r in records});powers={b:[] for b in betas}
    for record in records:
        if record['cohort']!=0:continue
        with np.load(record['path']) as z:t=z['interval_velocity'].astype(float)
        centered=t-t.mean((1,2),keepdims=True)
        p=abs(np.fft.fft2(centered))**2/250**4
        p[:,0,0]=0
        powers[record['beta']].append(p/t.var((1,2))[:,None,None])
    # Average normalized power equally by member/component within each beta.
    power=np.array([np.mean(powers[b],axis=(0,1)) for b in betas])
    controls=[('gaussian',w,gaussian_response((250,250),w)) for w in (4.,8.,16.,32.)]
    controls += [('disk',w,disk_response((250,250),w)) for w in (4.,8.,15.,24.,40.)]
    non_dc=frequencies((250,250))>0;reports=[]
    for knots in BASES:
        b=basis((250,250),knots);design=b[:,non_dc].T;rows=[]
        for kind,width,h in controls:
            fit=lsq_linear(design,h[non_dc],bounds=(0.,2.),tol=1e-11)
            approximation=np.einsum('i,iyx->yx',fit.x,b);approximation[0,0]=1
            error=np.sum(power*(approximation-h)**2,axis=(1,2))
            rows.append(dict(kind=kind,width_km=width,gains=fit.x,error_by_beta=error))
        maximum_gaussian=max(max(r['error_by_beta']) for r in rows if r['kind']=='gaussian')
        maximum_disk=max(max(r['error_by_beta']) for r in rows if r['kind']=='disk')
        reports.append(dict(wavelengths=knots,controls=rows,maximum_gaussian_error=maximum_gaussian,
                            maximum_disk_error=maximum_disk,
                            passes=bool(maximum_gaussian<=.005 and maximum_disk<=.01)))
    passing=[i for i,r in enumerate(reports) if i>0 and r['passes']]
    if not passing:raise ValueError('Refined basis control gate failed; inspect before fitting LK')
    chosen=passing[0]
    result=dict(selection_rule='First refined basis with maximum Gaussian error <=0.005 and disk error <=0.01 of truth variance over declared controls and beta; no LK data.',
        beta_order=betas,bases=reports,selected_index=chosen,
        selected_wavelengths=BASES[chosen],scope='Cohort 0 known-filter controls only; mean squared representation errors, not fitted LK response errors.')
    atomic_json(archive/'representation_preflight.json',clean(result))
    return BASES[chosen]


def build_bank(records,knots,archive):
    bnew=basis((250,250),knots);bold=basis((250,250),WAVELENGTHS)
    hs=[gaussian_response((250,250),w) for w in GAUSSIAN_WIDTHS]
    hs += [disk_response((250,250),w) for w in DISK_WIDTHS]
    offsets=[0];columns={k:[] for k in ('truth','point_truth','lk','refined','original','analytic','xy','gradient','rain')}
    means=[];variances=[];counts=[];tracked=[];rejected=[];precision=0.
    for index,record in enumerate(records):
        if checksum(Path(record['path']))!=record['sha256']:raise ValueError('Changed source payload')
        with np.load(record['path']) as z:
            t=z['interval_velocity'].astype(float);mask=~z['outlier_mask'];xy=z['xy'][mask]
            lk=z['velocity_m_s'][mask];pt=z['truth_velocity_m_s'][mask]
            rain=z['images_dbr'][0].astype(float)
            tracked.append(len(mask));rejected.append(int((~mask).sum()))
        mu=t.mean((1,2));ft=np.fft.fft2(t-mu[:,None,None]);n=len(xy)
        ts=sample(t,xy);means.append(mu);variances.append(t.var((1,2)));counts.append(n)
        if n:precision=max(precision,float(abs(ts-pt).max()))
        for name,b in [('refined',bnew),('original',bold)]:
            fields=np.fft.ifft2(ft[:,None]*b[None]).real
            values=sample(fields.reshape(-1,250,250),xy).reshape(n,2,len(b))
            columns[name].append(values)
        fields=np.fft.ifft2(ft[:,None]*np.array(hs)[None]).real
        columns['analytic'].append(sample(fields.reshape(-1,250,250),xy).reshape(n,2,len(hs)))
        columns['truth'].append(ts);columns['point_truth'].append(pt);columns['lk'].append(lk);columns['xy'].append(xy)
        gy,gx=np.gradient(rain);gradient=np.hypot(gx,gy)
        columns['gradient'].append(sample(gradient[None],xy)[:,0]);columns['rain'].append(sample(rain[None],xy)[:,0])
        offsets.append(offsets[-1]+n)
        if (index+1)%24==0:print(f'Stage B bank: {index+1}/{len(records)}',flush=True)
    arrays={k:np.concatenate(v) for k,v in columns.items()}
    arrays.update(offsets=np.array(offsets),means=np.array(means),variances=np.array(variances),
        support=np.array(counts),tracked=np.array(tracked),rejected=np.array(rejected),
        cohort=np.array([r['cohort'] for r in records]),member=np.array([r['member'] for r in records]),
        beta=np.array([r['beta'] for r in records]),wavelengths=knots)
    np.savez_compressed(archive/'bank.npz',**arrays)
    atomic_json(archive/'bank_audit.json',dict(maximum_sampled_grid_vs_archived_point_truth_m_s=precision,
        total_accepted=int(sum(counts)),total_tracked=int(sum(tracked)),total_rejected=int(sum(rejected)),
        available_per_vector_quality='No forward/backward or feature-quality scores archived; image gradient and first-field dBR available as context.',
        truth_convention='Primary decomposition uses sampled finite-interval grid truth for exact accounting; separately inverted archived point truth is retained for a precision sensitivity check.'))
    return arrays


def field_data(bank,indices,key,column=None):
    """Equal beta, field and component weights; physical residuals in m/s."""
    selected=[i for i in indices if bank['support'][i]>=20]
    counts={b:sum(bank['beta'][i]==b for i in selected) for b in np.unique(bank['beta'][selected])}
    x=[];y=[];w=[]
    for i in selected:
        lo,hi=bank['offsets'][i:i+2];n=hi-lo
        a=bank[key][lo:hi]
        if column is not None:a=a[:,:,column:column+1]
        x.append(a.reshape(-1,a.shape[-1]));y.append((bank['lk'][lo:hi]-bank['means'][i]).ravel())
        w.append(np.full(n*2,1/(len(counts)*counts[bank['beta'][i]]*2*n)))
    return np.concatenate(x),np.concatenate(y),np.concatenate(w)


def fit_coefficients(x,y,w,loss,penalty=0.):
    """Huber IRLS uses physical errors before weights, retaining all observations."""
    n=x.shape[1];rough=np.diff(np.eye(n),n=2,axis=0)/np.sqrt(max(n-2,1)) if n>2 else np.empty((0,n))
    g=np.ones(n);converged=False
    for iteration in range(80 if loss=='huber' else 1):
        error=x@g-y
        robust=np.minimum(1.,HUBER_DELTA/np.maximum(abs(error),1e-15)) if loss=='huber' else np.ones(len(y))
        weight=np.sqrt(w*robust)
        design=np.vstack([x*weight[:,None],np.sqrt(penalty)*rough])
        target=np.r_[y*weight,np.zeros(len(rough))]
        result=lsq_linear(design,target,bounds=(0.,2.),tol=1e-10,max_iter=300)
        if not result.success:raise RuntimeError('Bounded response solver did not converge')
        change=float(abs(result.x-g).max());g=result.x
        if loss=='ordinary' or change<1e-7:converged=True;break
    if not converged:raise RuntimeError('Huber IRLS did not converge')
    return g


def candidate_specifications():
    rows=[dict(name='identity',kind='identity',loss='ordinary',penalty=0.)]
    for key in ('refined','original'):
        for loss in LOSSES:
            for penalty in PENALTIES:
                rows.append(dict(name=f'{key}_{loss}_{penalty:g}',kind=key,loss=loss,penalty=penalty))
    for key,widths,offset in [('gaussian',GAUSSIAN_WIDTHS,0),('disk',DISK_WIDTHS,len(GAUSSIAN_WIDTHS))]:
        for loss in LOSSES:
            for j,width in enumerate(widths):
                rows.append(dict(name=f'{key}_{loss}_{width:g}',kind=key,loss=loss,penalty=0.,width_km=width,column=offset+j))
    return rows


def predict(bank,i,model):
    lo,hi=bank['offsets'][i:i+2]
    if model['kind']=='identity':return bank['truth'][lo:hi]
    key=model['kind'] if model['kind'] in ('refined','original') else 'analytic'
    x=bank[key][lo:hi]
    if key=='analytic':x=x[:,:,model['column']:model['column']+1]
    return bank['means'][i]+x@np.asarray(model['gains'])


def evaluate_mse(bank,indices,model):
    values=[]
    for i in indices:
        if bank['support'][i]<20:continue
        lo,hi=bank['offsets'][i:i+2]
        values.append(float(np.mean((bank['lk'][lo:hi]-predict(bank,i,model))**2)))
    return np.mean(values)


def fit_models(bank,archive):
    dev=np.flatnonzero(bank['cohort']==0);rows=[]
    cache={}
    # Cache fold designs once; candidate widths are scalar slices of analytic.
    for fold in range(4):
        train=dev[bank['member'][dev]%4!=fold]
        for key in ('refined','original','analytic'):cache[fold,key]=field_data(bank,train,key)
    for spec in candidate_specifications():
        scores=[]
        for fold in range(4):
            val=dev[bank['member'][dev]%4==fold];model=dict(spec)
            if spec['kind']!='identity':
                key=spec['kind'] if spec['kind'] in ('refined','original') else 'analytic'
                x,y,w=cache[fold,key]
                if key=='analytic':x=x[:,spec['column']:spec['column']+1]
                model['gains']=fit_coefficients(x,y,w,spec['loss'],spec['penalty'])
            scores.append(evaluate_mse(bank,val,model))
        # Equal fold sizes in independent blocks; support differences are explicit.
        row=dict(spec,fold_mse=scores,cv_mse=float(np.mean(scores)))
        rows.append(row)
    # Keep original basis as sensitivity, not eligible to win primary selection.
    candidates=[r for r in rows if r['kind']!='original']
    primary=min(candidates,key=lambda r:(r['cv_mse'],r['name']))
    winners=[next(r for r in rows if r['kind']=='identity')]
    for kind in ('gaussian','disk','refined','original'):
        for loss in LOSSES:
            winners.append(min([r for r in rows if r['kind']==kind and r['loss']==loss],key=lambda r:(r['cv_mse'],r['name'])))
    designs={key:field_data(bank,dev,key) for key in ('refined','original','analytic')}
    models=[]
    for winner in winners:
        model=dict(winner)
        if model['kind']!='identity':
            key=model['kind'] if model['kind'] in designs else 'analytic'
            x,y,w=designs[key]
            if key=='analytic':x=x[:,model['column']:model['column']+1]
            model['gains']=fit_coefficients(x,y,w,model['loss'],model['penalty'])
        else:model['gains']=[]
        models.append(model)
    selected=next(m for m in models if m['name']==primary['name'])
    # This is written before the test cohort enters any scoring/reporting routine.
    atomic_json(archive/'model_freeze.json',clean(dict(selection='Minimum mean untrimmed physical component MSE over four development member folds; original basis sensitivity excluded from primary selection.',
        primary=selected['name'],models=models,all_cv_candidates=rows,
        cohort_used=0,final_cohort_evaluated=False,bank_sha256=checksum(archive/'bank.npz'))))
    print(f'Frozen response: {selected["name"]}',flush=True)
    return models,selected


def error_budget(truth,filtered,observed,geometry):
    """Exact signed decomposition before ensemble summaries or medians."""
    d=filtered-truth;r=observed-filtered;e=observed-truth
    bias=np.array([e.mean(0),d.mean(0),r.mean(0)])
    mse=np.array([np.mean(e*e,0),np.mean(d*d,0),np.mean(r*r,0),2*np.mean(d*r,0)])
    dc=d-d.mean(0);rc=r-r.mean(0)
    variance=np.array([e.var(0),d.var(0),r.var(0),2*np.mean(dc*rc,0)])
    fields=[truth,observed,filtered,d,r,e]
    gamma=np.array([semivariance(a,geometry)[0] for a in fields])
    i,j,b=geometry;count=np.bincount(b,minlength=len(EDGES)-1)
    cross=[]
    for a,c in [(d,r),(filtered,r)]:
        q=np.full((2,len(count)),np.nan)
        for component in range(2):
            sums=np.bincount(b,weights=(a[j,component]-a[i,component])*(c[j,component]-c[i,component]),minlength=len(count))
            np.divide(sums,count,out=q[component],where=count>=30)
        cross.append(q)
    correlations=[]
    for a in (truth,filtered,d):
        aa=a-a.mean(0);den=np.sqrt(np.sum(aa*aa,0)*np.sum(rc*rc,0))
        correlations.append(np.divide(np.sum(aa*rc,0),den,out=np.full(2,np.nan),where=den>1e-20))
    uvden=np.sqrt(np.sum(rc[:,0]**2)*np.sum(rc[:,1]**2))
    uv=float(np.sum(rc[:,0]*rc[:,1])/uvden) if uvden>1e-20 else np.nan
    checks=np.array([abs(mse[0]-mse[1:].sum(0)).max(),abs(variance[0]-variance[1:].sum(0)).max(),
        np.nanmax(abs(gamma[5]-gamma[3]-gamma[4]-cross[0])),
        np.nanmax(abs(gamma[1]-gamma[2]-gamma[4]-cross[1]))])
    return dict(bias=bias,mse=mse,variance=variance,gamma=np.concatenate([gamma,np.array(cross)]),correlations=np.array(correlations),uv=uv,checks=checks)


def baseline(bank,archive):
    rows=[]
    for i in np.flatnonzero((bank['cohort']==0)&(bank['support']>=20)):
        lo,hi=bank['offsets'][i:i+2];e=bank['lk'][lo:hi]-bank['truth'][lo:hi]
        rows.append(dict(member=int(bank['member'][i]),beta=bank['beta'][i],n=hi-lo,
            bias=e.mean(0),mse=np.mean(e*e,0),normalised_mse=np.mean(e*e,0)/bank['variances'][i],
            absolute_component_error_percentiles=np.percentile(abs(e),[50,90,95,99],axis=0),
            fraction_components_exceeding_2m_s=np.mean(abs(e)>2,axis=0)))
    atomic_json(archive/'baseline_development.json',clean(dict(cohort=0,rows=rows,
        scope='Unfiltered LK-minus-sampled-truth error, written before response fitting.')))


def analyse(bank,models,primary,archive):
    shape=(len(models),len(bank['support']))
    arrays=dict(bias=np.full(shape+(3,2),np.nan),mse=np.full(shape+(4,2),np.nan),
        variance=np.full(shape+(4,2),np.nan),gamma=np.full(shape+(8,2,len(EDGES)-1),np.nan),
        correlations=np.full(shape+(3,2),np.nan),uv=np.full(shape,np.nan),
        tails=np.full(shape+(3,2),np.nan),abs_quantiles=np.full(shape+(4,2),np.nan))
    checks=np.zeros(4);primary_index=[m['name'] for m in models].index(primary['name'])
    primary_predictions=np.full_like(bank['lk'],np.nan)
    for i in range(len(bank['support'])):
        if bank['support'][i]<20:continue
        lo,hi=bank['offsets'][i:i+2];t=bank['truth'][lo:hi];y=bank['lk'][lo:hi]
        geometry=pair_indices(bank['xy'][lo:hi])
        for mi,model in enumerate(models):
            f=predict(bank,i,model);result=error_budget(t,f,y,geometry)
            for key in ('bias','mse','variance','gamma','correlations','uv'):arrays[key][mi,i]=result[key]
            checks=np.maximum(checks,result['checks'])
            r=y-f;standardised=abs(r)/np.sqrt(bank['variances'][i])
            arrays['tails'][mi,i]=np.array([np.mean(standardised>threshold,axis=0) for threshold in (1,2,3)])
            arrays['abs_quantiles'][mi,i]=np.percentile(abs(r),[50,90,95,99],axis=0)
            if mi==primary_index:primary_predictions[lo:hi]=f
        if (i+1)%24==0:print(f'Signed error accounting: {i+1}/{len(bank["support"])}',flush=True)
    if checks.max()>1e-8:raise ValueError(f'Error-budget identities failed: {checks}')
    arrays['primary_predictions']=primary_predictions
    np.savez_compressed(archive/'evaluation.npz',**arrays)
    atomic_json(archive/'accounting_audit.json',dict(maximum_errors=dict(zip(
        ['mean_square','centred_variance','error_increment','observed_increment'],checks)),
        mse_term_order=['total','filter_distortion','residual','twice_distortion_residual_cross'],
        gamma_order=['truth','observed','filtered','distortion','residual','total_error','distortion_residual_cross','filtered_residual_cross'],
        correlations_order=['residual_truth','residual_filtered','residual_distortion'],
        notes='All accounting precedes aggregation. Cross increments contain no extra half factor. Identity correlations with zero distortion are missing.'))
    return arrays


def summarize(bank,models,primary,arrays,archive):
    rows=[];rng=np.random.default_rng(2026112403)
    for mi,model in enumerate(models):
        for cohort in (0,1):
            for beta in np.unique(bank['beta']):
                selected=(bank['cohort']==cohort)&(bank['beta']==beta)&(bank['support']>=20)
                indices=np.flatnonzero(selected)
                normalised=np.mean(arrays['mse'][mi,indices]/bank['variances'][indices,None,:],axis=-1)
                physical=np.mean(arrays['mse'][mi,indices],axis=-1)
                draw=rng.integers(0,len(indices),size=(1000,len(indices)))
                supported=np.sum(np.isfinite(arrays['gamma'][mi,selected,0]),axis=0)
                row=dict(model=model['name'],cohort=cohort,beta=beta,supported_fields=len(indices),
                    physical_mse_terms_mean=np.mean(physical,axis=0),
                    common_normalised_mse_terms_mean=np.mean(normalised,axis=0),
                    physical_rmse_from_mean_mse=float(np.sqrt(np.mean(physical[:,2]))),
                    median_field_residual_rmse=float(np.median(np.sqrt(physical[:,2]))),
                    normalised_mse_terms_bootstrap_95=np.percentile(np.mean(normalised[draw],axis=1),[2.5,97.5],axis=0),
                    mean_component_bias=np.mean(arrays['bias'][mi,indices],axis=0),
                    median_residual_correlations=np.nanmedian(arrays['correlations'][mi,indices],axis=0),
                    median_residual_uv_correlation=np.nanmedian(arrays['uv'][mi,indices]),
                    mean_component_tail_fractions=np.mean(arrays['tails'][mi,indices],axis=0),
                    minimum_supported_bins_5_100=int(np.min(supported[:,FIT_BINS])),
                    formal_support_pass=bool(np.min(supported[:,FIT_BINS])>=24))
                rows.append(row)
    mi=[m['name'] for m in models].index(primary['name']);dominance=[]
    for cohort in (0,1):
        selected=(bank['cohort']==cohort)&(bank['support']>=20)
        block=[]
        for member in np.unique(bank['member'][selected]):
            idx=selected&(bank['member']==member)
            block.append(dict(member=int(member),total=float(np.mean(arrays['mse'][mi,idx,0])),
                              residual=float(np.mean(arrays['mse'][mi,idx,2]))))
        r=np.array([b['residual'] for b in block]);top=np.argsort(r)[::-1]
        dominance.append(dict(cohort=cohort,blocks=block,
            largest_block_fraction=float(r[top[0]]/r.sum()),largest_three_fraction=float(r[top[:3]].sum()/r.sum())))
    result=dict(primary=primary['name'],rows=rows,tail_dominance=dominance,
        scope='Two random cohorts, one rainfall environment. Cohort 1 is descriptive held-out development; previously used for engineering and fails the 24-member variogram support gate in some bins.',
        bootstrap='Rows resample independent members within beta/cohort, never vectors or components; beta conditions remain paired for comparisons.',
        supported_counts={str(c):int(np.sum((bank['cohort']==c)&(bank['support']>=20))) for c in (0,1)})
    atomic_json(archive/'summary.json',clean(result));return result


def response_curve(model,knots,shape=(250,250)):
    if model['kind']=='identity':return np.ones(shape)
    if model['kind'] in ('refined','original'):
        b=basis(shape,knots if model['kind']=='refined' else WAVELENGTHS)
        h=np.einsum('i,iyx->yx',model['gains'],b)
    else:
        h=(gaussian_response(shape,model['width_km']) if model['kind']=='gaussian' else disk_response(shape,model['width_km']))*model['gains'][0]
    h[0,0]=1;return h


def response_bootstrap(bank,model,archive):
    if model['kind']=='identity':
        atomic_json(archive/'response_uncertainty.json',dict(identity_selected=True,scope='Identity has no fitted response coefficients.'))
        return
    dev=np.flatnonzero(bank['cohort']==0);members=np.arange(32);rng=np.random.default_rng(2026112404);gains=[]
    key=model['kind'] if model['kind'] in ('refined','original') else 'analytic'
    for repeat in range(BOOTSTRAPS):
        draws=rng.choice(members,size=32,replace=True)
        indices=np.concatenate([dev[bank['member'][dev]==m] for m in draws])
        x,y,w=field_data(bank,indices,key,model.get('column'))
        gains.append(fit_coefficients(x,y,w,model['loss'],model['penalty']))
        if (repeat+1)%16==0:print(f'Response uncertainty: {repeat+1}/{BOOTSTRAPS}',flush=True)
    atomic_json(archive/'response_uncertainty.json',clean(dict(gains=gains,percentiles=np.percentile(gains,[2.5,50,97.5],axis=0),
        scope='Development member bootstrap, retaining all beta conditions; conditional on selected family, width, penalty and loss. Does not include model-selection uncertainty.')))


def context_diagnostics(bank,arrays,archive):
    predicted=arrays['primary_predictions'];rows=[];hist_edges=np.linspace(-4,4,81);hist={}
    # Context quantile edges are determined on development supported locations.
    for predictor in ('gradient','rain'):
        values=[]
        for i in np.flatnonzero((bank['cohort']==0)&(bank['support']>=20)):
            lo,hi=bank['offsets'][i:i+2];values.append(bank[predictor][lo:hi])
        edges=np.unique(np.quantile(np.concatenate(values),np.linspace(0,1,6)))
        edges[0]=-np.inf;edges[-1]=np.inf
        for cohort in (0,1):
            per_bin=[[] for _ in range(len(edges)-1)]
            for i in np.flatnonzero((bank['cohort']==cohort)&(bank['support']>=20)):
                lo,hi=bank['offsets'][i:i+2];r=bank['lk'][lo:hi]-predicted[lo:hi]
                bins=np.clip(np.searchsorted(edges,bank[predictor][lo:hi],side='right')-1,0,len(edges)-2)
                for b in range(len(edges)-1):
                    if (bins==b).sum()>=5:per_bin[b].append(float(np.mean(r[bins==b]**2)))
            rows.append(dict(predictor=predictor,cohort=cohort,edges=edges,
                mean_field_mse=[float(np.mean(a)) if a else np.nan for a in per_bin],
                contributing_fields=[len(a) for a in per_bin]))
    for cohort in (0,1):
        for kind in ('total','residual'):
            counts=[];tail=[]
            for i in np.flatnonzero((bank['cohort']==cohort)&(bank['support']>=20)):
                lo,hi=bank['offsets'][i:i+2]
                error=bank['lk'][lo:hi]-(bank['truth'][lo:hi] if kind=='total' else predicted[lo:hi])
                z=error/np.sqrt(bank['variances'][i]);a=np.array([np.histogram(z[:,c],hist_edges)[0]/len(z) for c in (0,1)])
                counts.append(a);tail.append(np.mean(abs(z)>4,axis=0))
            hist[f'{cohort}_{kind}']=dict(density=np.mean(counts,axis=0)/np.diff(hist_edges),outside_fraction=np.mean(tail,axis=0))
    result=dict(context=rows,hist_edges=hist_edges,histograms=hist,
        scope='Context bins use pooled development quantiles; bin MSE summaries weight contributing fields equally. dBR and its spatial gradient are contexts, not independently validated LK quality scores. No temporal-evolution predictor exists in this transport-only experiment.')
    atomic_json(archive/'residual_diagnostics.json',clean(result));return result


def figures(bank,models,primary,arrays,diagnostics,summary,archive):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    output=ROOT/'figs';output.mkdir(exist_ok=True)
    mi=[m['name'] for m in models].index(primary['name'])
    def save(fig,name,caption):
        for ext in ('pdf','png'):fig.savefig(output/f'{name}.{ext}',dpi=400,bbox_inches='tight')
        (output/f'{name}_caption.txt').write_text(caption+'\n')
        atomic_json(output/f'{name}_provenance.json',dict(archive=str(archive),
            bank_sha256=checksum(archive/'bank.npz'),evaluation_sha256=checksum(archive/'evaluation.npz'),
            freeze_sha256=checksum(archive/'model_freeze.json'),source_sha256=checksum(Path(__file__))))
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,3.7));wavelength=np.geomspace(2.,250.,400);f=1/wavelength
    def curve(model):
        if model['kind']=='identity':return np.ones(len(f))
        if model['kind'] in ('original','refined'):
            knots=WAVELENGTHS if model['kind']=='original' else bank['wavelengths']
            return np.interp(np.log(f),np.log(1/knots),model['gains'])
        if model['kind']=='gaussian':return model['gains'][0]*np.exp(-2*np.pi**2*model['width_km']**2*f*f)
        # Plot the actual discrete disk's response sampled along a grid axis;
        # the slight lattice anisotropy is not replaced by a continuum formula.
        h=response_curve(model,bank['wavelengths']);freq=np.fft.fftfreq(250)[:125]
        return np.interp(f,freq,h[0,:125])
    selected=[]
    for kind in ('refined','original','gaussian','disk'):
        for loss in (LOSSES if kind=='refined' else [min([m for m in models if m['kind']==kind],key=lambda m:m['cv_mse'])['loss']]):
            selected.append(next(m for m in models if m['kind']==kind and m['loss']==loss))
    styles=['-','--',':','-.',(0,(5,2,1,2))]
    for j,m in enumerate(selected):
        label=m['kind']+' '+m['loss']
        if m['kind'] in ('gaussian','disk'):label+=f' ({m["width_km"]:g} km)'
        ax.plot(wavelength,curve(m),ls=styles[j],color=str(.12+j*.12),lw=1.4,label=label)
    uncertainty=json.loads((archive/'response_uncertainty.json').read_text())
    if 'gains' in uncertainty:
        curves=np.array([curve(dict(primary,gains=g)) for g in uncertainty['gains']])
        lo,hi=np.percentile(curves,[2.5,97.5],axis=0);ax.fill_between(wavelength,lo,hi,color='0.85',zorder=0)
    ax.axhline(1,color='0.65',lw=.7);ax.axhline(0,color='0.65',lw=.7)
    ax.set(xscale='log',xlabel='Wavelength (km)',ylabel='Amplitude response',xlim=(2,250));ax.legend(frameon=False,fontsize=8)
    fig.tight_layout()
    save(fig,'lk_joint_response','Effective isotropic spatial amplitude responses fitted to accepted LK vectors and matched finite-interval truth. All choices use cohort 0 (32 independent member blocks with paired beta=2.3,2.7,3.1); the original six-band fit is sensitivity only. Curves compare the best development-CV Gaussian, circular average and original-basis fits, and ordinary and Huber refined-basis fits. Gaussian widths are sigma; circular widths are radius. Disk curves sample the discrete Fourier response along a grid axis. Mean motion is preserved separately, with no filtered-variance renormalisation. Grey band: 95% percentile interval from 128 development member-block bootstrap fits of the selected response, conditional on its selected family, width, penalty and loss. It excludes model-selection and environmental uncertainty. Response gains are bounded [0,2] for radial bases; their fit does not establish independent residual noise or a unique physical LK kernel. Primary model and all CV scores are recorded in the run archive.')
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.5),sharey=True)
    labels=['Total','Filter','Residual','Cross'];colors=['0.1','0.4','0.65','0.85'];betas=np.unique(bank['beta'])
    for cohort,ax in enumerate(axs):
        for term in range(4):
            values=[next(r for r in summary['rows'] if r['model']==primary['name'] and r['cohort']==cohort and r['beta']==b)['common_normalised_mse_terms_mean'][term] for b in betas]
            ax.bar(np.arange(3)+(term-1.5)*.18,values,width=.18,color=colors[term],edgecolor='black',linewidth=.4,label=labels[term])
        ax.axhline(0,color='black',lw=.7);ax.set_xticks(range(3),[str(b) for b in betas]);ax.set_xlabel('Input beta');ax.set_title('Development' if cohort==0 else 'Held-out cohort')
    axs[0].set_ylabel('MSE term / truth variance');axs[0].legend(frameon=False,fontsize=8);fig.tight_layout()
    save(fig,'lk_joint_error_budget','Signed mean-square error decomposition for the development-selected response. Per field and component, total LK-minus-truth error e equals filter distortion d plus residual r; MSE(e)=MSE(d)+MSE(r)+2 mean(d r). Bars show these four terms, divided by original complete-grid component truth variance, averaged over U/V within a field and then over eligible fields. Unlike independently aggregated medians, these mean terms retain the accounting identity. All accepted vectors enter; eligibility requires 20 locations. The cross term is signed and is not an independent noise variance. The second cohort was excluded from model selection but previously used in engineering, and some variogram bins fail the 24-of-32 support gate; results are descriptive single-environment development findings. Beta conditions are paired within member blocks.')
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.1),sharex=True);h=(EDGES[:-1]+EDGES[1:])/2
    for cohort in (0,1):
        pick=(bank['cohort']==cohort)&(bank['beta']==2.7)&(bank['support']>=20)
        value=arrays['gamma'][mi,pick]/bank['variances'][pick,None,:,None]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning);curves=np.nanmean(value,axis=(0,2))
        for j,label,style in [(0,'Truth','-'),(1,'LK','--'),(2,'Filtered',':')]:axs[0,cohort].plot(h,curves[j],style,color='black',label=label)
        for j,label,style,color in [(5,'Total','-','0'),(3,'Filter','--','0.25'),(4,'Residual',':','0.45'),(6,'Cross','-.','0.6')]:axs[1,cohort].plot(h,curves[j],ls=style,color=color,label=label)
        axs[0,cohort].set_title('Development' if cohort==0 else 'Held-out cohort');axs[1,cohort].axhline(0,color='0.6',lw=.7)
        axs[1,cohort].set(xscale='log',xlabel='Separation (km)',xlim=(5,100))
    axs[0,0].set_ylabel('Semivariance / truth variance');axs[1,0].set_ylabel('Error term / truth variance')
    axs[0,0].legend(frameon=False,fontsize=8);axs[1,0].legend(frameon=False,fontsize=8);fig.tight_layout()
    save(fig,'lk_joint_structure','Matched-support q=2 spatial diagnostics for beta=2.7. Top: truth, accepted LK and development-selected filtered-truth semivariograms. Bottom: total-error, filter-distortion and residual semivariograms and the signed distortion/residual increment cross term. Ordinary non-wrapping pairs use the same locations for every term; bins require 30 pairs and fields require 20 vectors. Curves average component-normalized physical semivariances over U/V and then eligible fields in each bin. The bottom terms retain their additive identity on identical support. Pair support varies by bin, with held-out minima below 24 of 32; these are descriptive diagnostics. Responses were fitted to paired vectors rather than variograms. The displayed 5–100 km range is the declared principal comparison band; no irregular-point FFT is used.')
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.1),sharey=True)
    edges=np.array(diagnostics['hist_edges']);mid=(edges[:-1]+edges[1:])/2
    for c,ax in enumerate(axs):
        for kind,style in [('total','--'),('residual','-')]:
            ax.plot(mid,diagnostics['histograms'][f'1_{kind}']['density'][c],style,color='black',label=kind.capitalize())
        ax.set(xlabel='Error / truth SD',title='U' if c==0 else 'V',xlim=(-4,4))
    axs[0].set_ylabel('Density');axs[0].legend(frameon=False);fig.tight_layout()
    save(fig,'lk_joint_residual_density','Held-out component error distributions before filtering (total LK-minus-truth error) and relative to the development-selected filtered truth (residual). Each field/component is normalized by original complete-grid truth SD; histogram mass weights eligible fields equally, rather than pooling feature-rich fields preferentially. All accepted vectors remain in evaluation. The displayed interval is −4 to 4 truth SD, without renormalizing the retained mass; omitted tail fractions and physical error quantiles are stored in residual_diagnostics.json and evaluation.npz. These distributions combine tracking error, effective-filter inadequacy and other departures; Gaussian independence is not assumed. U and V errors need not be independent.')


def run(archive):
    ensure_writable(archive)
    if archive.exists():raise FileExistsError('Use a new archive; source and completed runs are immutable')
    archive.mkdir(parents=True);(archive/'source').mkdir()
    for name in ('joint_response.py','response_filters.py'):
        shutil.copy2(ROOT/'src/psteps_advect'/name,archive/'source'/name)
    inv_path=ENGINEERING/'reuse_inventory.json';inv=json.loads(inv_path.read_text());records=inv['selected']
    shutil.copy2(inv_path,archive/'input_inventory.json')
    # Save choices before reading LK values or fitting any candidate response.
    atomic_json(archive/'experiment.json',clean(dict(stage='B',date='2026-11-24',
        source_inventory=str(inv_path),inventory_sha256=checksum(inv_path),
        basis_options=BASES,gaussian_widths=GAUSSIAN_WIDTHS,disk_widths=DISK_WIDTHS,
        penalties=PENALTIES,losses=LOSSES,huber_threshold_m_s=HUBER_DELTA,
        folds='Development member modulo 4, preserving paired beta conditions',
        selection='Minimum mean untrimmed physical paired-vector MSE across development folds; original basis sensitivity excluded',
        gain_bounds=[0,2],minimum_vectors=20,minimum_pairs=30,minimum_member_support=24,
        variogram_edges_km=EDGES,bootstrap_repeats=BOOTSTRAPS,
        preflight_gate='First refined basis with Gaussian representation MSE <=0.005 and disk <=0.01 truth variance across declared controls and beta',
        scope='Reuse-only, one rain environment, no new LK or prospective simulations; cohort 1 engineering history means descriptive held-out development only.')))
    knots=control_preflight(records,archive);bank=build_bank(records,knots,archive)
    baseline(bank,archive);models,primary=fit_models(bank,archive)
    arrays=analyse(bank,models,primary,archive);summary=summarize(bank,models,primary,arrays,archive)
    response_bootstrap(bank,primary,archive);diagnostics=context_diagnostics(bank,arrays,archive)
    figures(bank,models,primary,arrays,diagnostics,summary,archive)
    atomic_json(archive/'status.json',dict(complete=True,stage='B',primary=primary['name'],
        bank_sha256=checksum(archive/'bank.npz'),evaluation_sha256=checksum(archive/'evaluation.npz')))
    print(f'Stage B complete: {archive}',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,default=DEFAULT_ARCHIVE)
    args=parser.parse_args();run(args.archive)


if __name__=='__main__':main()
