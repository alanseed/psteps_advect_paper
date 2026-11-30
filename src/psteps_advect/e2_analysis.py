"""Development-only Gaussian calibration and frozen E2 transfer evaluation."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import fftconvolve

from .cases_io import atomic_json, digest
from .e2_sources import checksum, serial
from .e2_numerics import WIDTHS, METHODS, paired_budget, variogram_budget
from .response_filters import FIT_BINS
from .spatial_structure import EDGES


def grid_variogram(field):
    """All ordinary valid-grid pairs; zero-padding prevents periodic pairing."""
    field=np.asarray(field,float); valid=np.isfinite(field).all(axis=0)
    m=valid.astype(float); z=np.where(valid[None],field,0.)
    n,mcols=valid.shape
    yy,xx=np.mgrid[-n+1:n,-mcols+1:mcols]
    distance=np.hypot(xx,yy); use=distance>0
    count=np.rint(fftconvolve(m,m[::-1,::-1],mode='full'))
    counts=np.histogram(distance[use],EDGES,weights=count[use])[0]
    curves=[]
    for a in z:
        numerator=(fftconvolve(a*a,m[::-1,::-1],mode='full')+
                   fftconvolve(m,(a*a)[::-1,::-1],mode='full')-
                   2*fftconvolve(a,a[::-1,::-1],mode='full'))
        sums=np.histogram(distance[use],EDGES,weights=numerator[use]/2)[0]
        curves.append(np.divide(sums,counts,out=np.full(len(counts),np.nan),where=counts>0))
    return np.array(curves),counts


def load_bank(root, split, dense_diagnostics=False):
    """Construct expected paths from the frozen design; never scan the other split."""
    root=Path(root); c=json.loads((root/'experiment.json').read_text()); bank=[]
    jobs=[j for j in c['jobs'] if j['split']==split]
    for j in jobs:
        for beta in c['betas']:
            for amp in c['amplitudes']:
                key=f'e{j["environment"]}_m{j["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
                path=root/'pairs'/f'{key}.npz'; record=path.with_suffix('.json')
                if not record.exists():
                    raise ValueError(f'Incomplete {split} bank: {key}')
                r=json.loads(record.read_text())
                if checksum(path)!=r['payload_sha256']:
                    raise ValueError('Pair payload changed')
                with np.load(path,allow_pickle=False) as z:
                    eligible=z['eligible']; xy=z['xy'][eligible]
                    pred=z['predictions'][:,eligible].copy(); y=z['velocity_m_s'][eligible].copy()
                    interior_margin=c['interior_margin_pixels']
                    interior=z['boundary_valid'][eligible].copy() if 'boundary_valid' in z.files else ((np.min(np.column_stack([xy,249-xy]),axis=1)>=interior_margin) if interior_margin is not None else np.zeros(len(xy),bool))
                    gamma={k[6:]:z[k].copy() for k in z.files if k.startswith('gamma_')}
                    pair_counts=z['pair_counts'].copy()
                    # Context descriptors are read at the same accepted locations.
                    from .e2_numerics import sample
                    first=z['after_dbr'] if c.get('tracking_direction')=='backward' else z['before_dbr']
                    gy,gx=np.gradient(first)
                    context=sample(np.stack([first,np.hypot(gx,gy)]),xy)
                    dense={}
                    if dense_diagnostics:
                        from .e2_numerics import smooth
                        truth=z['interval_velocity']; filtered,mask=smooth(truth,8.)
                        matched=truth.copy();matched[:,~mask]=np.nan
                        for name,value in [('full_truth',truth),('matched_truth',matched),('filtered_truth',filtered)]:
                            curve,count=grid_variogram(value)
                            dense[name]=dict(curve=curve,pair_counts=count)
                bank.append(dict(record=r, x=pred, y=y, xy=xy, interior=interior,
                                 context=context, gamma=gamma, pair_counts=pair_counts,
                                 scorable=bool(len(y)>=20), group=(j['environment'],beta,amp), block=j['block'],
                                 mean=np.array(r['mean_truth_m_s']), variance=np.array(r['variance_truth_m2_s2']),dense=dense))
    return c, bank


def eligible(rows):
    return [r for r in rows if r['scorable']]


def weights(rows):
    counts=defaultdict(int)
    for r in rows:
        counts[r['group']]+=1
    return [1/(len(counts)*counts[r['group']]) for r in rows]


def mean_loss(rows, width_index, gain, loss='ordinary'):
    rows=eligible(rows)
    if not rows:
        return float('inf')
    losses=[]
    for r in rows:
        p=r['mean']+gain*(r['x'][width_index]-r['mean'])
        residual=r['y']-p
        if loss=='ordinary':
            values=residual**2
        else:
            a=abs(residual); values=np.where(a<=1.,residual**2,2*a-1.)
        losses.append(np.mean(values))
    return float(np.dot(weights(rows),losses))


def fit_gain(rows, width_index, loss):
    rows=eligible(rows)
    if not rows:
        raise ValueError('No supported development observations')
    if loss=='ordinary':
        xx=xy=0.
        for r,w in zip(rows,weights(rows)):
            x=r['x'][width_index]-r['mean']; y=r['y']-r['mean']
            xx+=w*np.mean(x*x); xy+=w*np.mean(x*y)
        return float(np.clip(xy/xx,0.,2.))
    return float(minimize_scalar(lambda g:mean_loss(rows,width_index,g,loss),
                 bounds=(0.,2.),method='bounded',options={'xatol':1e-8}).x)


def calibrate(rows):
    """Four block folds; choose width/loss/unit-gain policy by physical OOF MSE."""
    candidates=[]
    for wi,width in enumerate(WIDTHS,1):
        for loss,unit in [('ordinary',True),('ordinary',False),('huber',False)]:
            scores=[]; gains=[]
            for fold in range(4):
                train=[r for r in rows if r['block']%4!=fold]
                held=[r for r in rows if r['block']%4==fold]
                g=1. if unit else fit_gain(train,wi,loss)
                scores.append(mean_loss(held,wi,g)); gains.append(g)
            candidates.append(dict(width=width, index=wi, loss=loss, unit_gain=unit,
                fold_mse=scores, fold_gains=gains, cv_mse=float(np.mean(scores))))
    finite=[m for m in candidates if np.isfinite(m['cv_mse'])]
    if not finite:
        raise ValueError('All CV folds are unsupported')
    best=min(m['cv_mse'] for m in finite)
    tied=[m for m in finite if abs(m['cv_mse']-best)<=1e-12]
    chosen=min(tied,key=lambda m:(not m['unit_gain'],abs(m['width']-8.),m['width'],m['loss']))
    chosen={**chosen,'gain':1. if chosen['unit_gain'] else fit_gain(rows,chosen['index'],chosen['loss'])}
    return chosen,candidates


def fit(root):
    root=Path(root); c,bank=load_bank(root,'development')
    if c['stage']!='main':
        raise ValueError('Pilot trials never enter scientific calibration')
    verification=json.loads((root/'verification_development.json').read_text())
    if not verification['passed'] or verification['pairs']!=len(bank) or verification['experiment_sha256']!=checksum(root/'experiment.json'):
        raise ValueError('Development bank must pass its frozen audit before fitting')
    out=root/'analysis'; out.mkdir(exist_ok=True)
    if (out/'development_model.json').exists():
        raise ValueError('Development model is immutable; use its frozen result')
    chosen,candidates=calibrate(bank)
    print(f'Development CV complete: sigma={chosen["width"]}, gain={chosen["gain"]:.6f}',flush=True)
    observed=np.concatenate([r['context'] for r in eligible(bank)])
    context_edges=[np.unique(np.quantile(observed[:,i],[0,.25,.5,.75,1.])).tolist() for i in range(2)]
    model=dict(schema=1, chosen=chosen, candidates=candidates, context_edges=context_edges,
        experiment_sha256=checksum(root/'experiment.json'), analysis_source_sha256=checksum(__file__),
        development_verification_sha256=checksum(root/'verification_development.json'),
        development_pairs=[dict(key=r['record']['key'],sha256=r['record']['payload_sha256']) for r in bank],
        development_scorable_pairs=sum(r['scorable'] for r in bank),
        interpretation='Shared U/V model chosen with equal field, condition/environment and fold weights. No transfer arrays loaded.')
    atomic_json(out/'development_model.json',serial(model))
    shutil.copyfile(__file__,out/'analysis_source.py')
    return model


def bootstrap_mean(values, rng, draws=1000):
    values=np.asarray(values,float)
    if not np.isfinite(values).any():
        return dict(mean=None, lower=None, upper=None, supported_members=0, bootstrap_replicates=0)
    ix=rng.integers(0,len(values),(draws,len(values)))
    a=values[ix]; count=np.isfinite(a).sum(axis=1)
    means=np.divide(np.nansum(a,axis=1),count,out=np.full(draws,np.nan),where=count>0)
    return dict(mean=float(np.nanmean(values)),lower=float(np.nanquantile(means,.025)),
        upper=float(np.nanquantile(means,.975)),supported_members=int(np.isfinite(values).sum()),
        bootstrap_replicates=int(np.isfinite(means).sum()))


def context_moments(context, residual, edges):
    output=[]
    for c,boundaries in enumerate(edges):
        bins=[]
        for i,(lo,hi) in enumerate(zip(boundaries[:-1],boundaries[1:])):
            use=(context[:,c]>=lo)&((context[:,c]<=hi) if i==len(boundaries)-2 else (context[:,c]<hi))
            bins.append(dict(n=int(use.sum()), bias=residual[use].mean(axis=0) if use.any() else None,
                             mse=np.mean(residual[use]**2,axis=0) if use.any() else None))
        output.append(bins)
    return output


def directional_residual(xy, residual):
    from .response_filters import pair_indices
    i,j,bins=pair_indices(xy); delta=xy[j]-xy[i]
    angle=np.degrees(np.arctan2(delta[:,1],delta[:,0]))%180
    result=[]
    for centre in [0.,45.,90.,135.]:
        use=np.minimum(abs(angle-centre),180-abs(angle-centre))<=22.5
        count=np.bincount(bins[use],minlength=len(EDGES)-1)
        out=np.full((2,len(count)),np.nan)
        for c in range(2):
            sums=np.bincount(bins[use],weights=(residual[j[use],c]-residual[i[use],c])**2/2,minlength=len(count))
            np.divide(sums,count,out=out[c],where=count>=30)
        result.append(dict(angle_degrees=centre,count=count,gamma=out))
    return result


def evaluate_field(r,model,context_edges):
    base=dict(key=r['record']['key'], environment=r['group'][0],beta=r['group'][1],amplitude=r['group'][2],
              block=r['block'],n=len(r['y']),interior_n=int(r['interior'].sum()),status=r['record']['status'])
    if not r['scorable']:
        return base
    t=r['x'][0]; y=r['y']
    calibrated=r['mean']+model['gain']*(r['x'][model['index']]-r['mean'])
    predictions=list(r['x'])+[calibrated]
    budgets={name:paired_budget(t,p,y) for name,p in zip(METHODS+['calibrated'],predictions)}
    mse=np.array([budgets[name]['mse_r'] for name in METHODS+['calibrated']])
    base.update(variance_truth=r['variance'],sampled_truth_variance=t.var(axis=0),budgets=budgets,
        dense_curves=r.get('dense',{}),
        mse=mse, normalized_mse=mse/r['variance'],
        D=float(np.mean((mse[3]-mse[-1])/r['variance'])),
        identity_improvement=float(np.mean((mse[0]-mse[3])/r['variance'])),
        identity_improvement_physical=float(np.mean(mse[0]-mse[3])),
        interior_mse=np.array([np.mean((y[r['interior']]-p[r['interior']])**2,axis=0) for p in predictions]) if r['interior'].sum()>=20 else None,
        gaussian8_curves=r['gamma'],pair_counts=r['pair_counts'],
        residual_directional=directional_residual(r['xy'],y-r['x'][3]),
        residual_context=context_moments(r['context'],y-r['x'][3],context_edges))
    cal_curves,_=variogram_budget(r['xy'],t,calibrated,y)
    base['calibrated_curves']=cal_curves
    return base


def report(root, calibration_bootstraps=1000):
    root=Path(root); out=root/'analysis'; frozen=json.loads((out/'development_model.json').read_text())
    if checksum(__file__)!=frozen['analysis_source_sha256']:
        raise ValueError('Analysis implementation changed since model freeze')
    if checksum(root/'experiment.json')!=frozen['experiment_sha256']:
        raise ValueError('Experiment changed since model freeze')
    verification=json.loads((root/'verification.json').read_text())
    if not verification['passed'] or verification['experiment_sha256']!=checksum(root/'experiment.json'):
        raise ValueError('Complete main bank must pass its audit before transfer reporting')
    for row in frozen['development_pairs']:
        if checksum(root/'pairs'/f'{row["key"]}.npz')!=row['sha256']:
            raise ValueError('Development payload changed after model freeze')
    model=frozen['chosen']; c,dev=load_bank(root,'development',True); _,test=load_bank(root,'transfer',True)
    print(f'Loaded development/transfer banks: {len(dev)}/{len(test)} pairs',flush=True)
    fields=[evaluate_field(r,model,frozen['context_edges']) for r in dev+test]
    atomic_json(out/'per_field_scores.json',serial(fields))
    lookup={r['key']:r for r in fields}; rng=np.random.default_rng(2026112609)
    conditions=[]; bygroup=defaultdict(list)
    for r in test:
        bygroup[r['group']].append(r)
    for group,rows in sorted(bygroup.items()):
        rows=sorted(rows,key=lambda r:r['block']); scored=[lookup[r['record']['key']] for r in rows]
        D=np.array([r.get('D',np.nan) for r in scored]); improvement=np.array([r.get('identity_improvement',np.nan) for r in scored])
        contrast=bootstrap_mean(D,rng); identity=bootstrap_mean(improvement,rng)
        supported=[r for r in scored if 'D' in r]
        bin_support=np.sum([r['pair_counts']>=30 for r in supported],axis=0) if supported else np.zeros(len(EDGES)-1)
        formal=bool(np.all(bin_support[FIT_BINS]>=24))
        state=('unresolved_support' if contrast['supported_members']<24 or not formal else
               'supported_margin' if contrast['upper']<=.05 else
               'exceeds_margin' if contrast['lower']>.05 else 'unresolved_precision')
        vector_state=('unresolved_support' if contrast['supported_members']<24 else
                      'supported_margin' if contrast['upper']<=.05 else
                      'exceeds_margin' if contrast['lower']>.05 else 'unresolved_precision')
        profiles={name:float(np.mean([np.mean(r['normalized_mse'][i]) for r in supported])) if supported else None
                  for i,name in enumerate(METHODS+['calibrated'])}
        curves={}
        if supported:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                for kind in ['t','p','y','d','r','e','dr','pr']:
                    a=np.array([r['gaussian8_curves'][kind]/r['variance_truth'][:,None] for r in supported])
                    draws=rng.integers(0,len(a),(1000,len(a)))
                    boot=np.nanmean(a[draws],axis=1)
                    curves[kind]=dict(mean=np.nanmean(a,axis=0),lower=np.nanquantile(boot,.025,axis=0),upper=np.nanquantile(boot,.975,axis=0))
        conditions.append(dict(environment=group[0],beta=group[1],amplitude=group[2],state=state,vector_state=vector_state,D=contrast,
            identity_improvement=identity,smoothing_benefit_resolved=identity['lower'] is not None and identity['lower']>0,
            pair_bin_supported_members=bin_support,formal_variogram_supported=formal,profiles=profiles,
            gaussian8_normalized_curves=curves,
            component_mse=np.mean([r['mse'][3] for r in supported],axis=0) if supported else None,
            median_field_rmse=float(np.median([np.sqrt(np.mean(r['mse'][3])) for r in supported])) if supported else None))
    beta_contrasts=[]
    for environment in sorted({g[0] for g in bygroup}):
        for amplitude in c['amplitudes']:
            for beta in [2.3,3.1]:
                a={r['block']:lookup[r['record']['key']].get('D',np.nan) for r in bygroup[(environment,beta,amplitude)]}
                b={r['block']:lookup[r['record']['key']].get('D',np.nan) for r in bygroup[(environment,2.7,amplitude)]}
                beta_contrasts.append(dict(environment=environment, amplitude=amplitude, beta=beta,reference_beta=2.7,
                     contrast=bootstrap_mean([a[i]-b[i] for i in range(32)],rng)))
    # Refit width/gain using only development blocks, with the selected CV loss
    # held fixed. Resampling is paired across all beta/amplitude conditions.
    calibration=[]
    for draw in range(calibration_bootstraps):
        if draw%100==0:
            print(f'Development calibration bootstrap: {draw}/{calibration_bootstraps}',flush=True)
        selected=[]
        for environment in sorted({r['group'][0] for r in dev}):
            ix=rng.integers(0,32,32)
            for block in ix:
                selected.extend(r for r in dev if r['group'][0]==environment and r['block']==block)
        candidates=[]
        for wi,width in enumerate(WIDTHS,1):
            g=1. if model['unit_gain'] else fit_gain(selected,wi,model['loss'])
            candidates.append(dict(width=width,gain=g,loss=mean_loss(selected,wi,g,model['loss'])))
        chosen=min(candidates,key=lambda m:(m['loss'],abs(m['gain']-1),abs(m['width']-8)))
        calibration.append(chosen)
    states=[r['state'] for r in conditions]
    outcome=('supported_bounded_adequacy' if all(s=='supported_margin' for s in states) else
             'measurable_transfer_failure' if any(s=='exceeds_margin' for s in states) else 'unresolved_support_or_precision')
    vector_states=[r['vector_state'] for r in conditions]
    vector_outcome=('supported_bounded_adequacy' if all(s=='supported_margin' for s in vector_states) else
                    'measurable_transfer_failure' if any(s=='exceeds_margin' for s in vector_states) else 'unresolved_support_or_precision')
    summary=dict(outcome=outcome,vector_outcome=vector_outcome,development_model=model,model_sha256=checksum(out/'development_model.json'),
        pairs=len(fields),independent_blocks=len(c['jobs']),conditions=conditions,beta_contrasts=beta_contrasts,
        resolved_beta_dependence=any(r['contrast']['lower'] is not None and
           (r['contrast']['lower']>0 or r['contrast']['upper']<0) for r in beta_contrasts),
        calibration_bootstrap=dict(draws=calibration_bootstraps,selected_loss=model['loss'],
            note='Refit declared widths/gain under frozen CV-selected loss and unit/free-gain policy; does not reselect the loss by nested CV.',
            width_quantiles=np.quantile([m['width'] for m in calibration],[.025,.5,.975]),
            gain_quantiles=np.quantile([m['gain'] for m in calibration],[.025,.5,.975])),
        interior_supported_fields=sum(r.get('interior_mse') is not None for r in fields),
        limitations=['Six fixed rainfall parameter environments; not sampled storm-population uncertainty.',
            'One fixed coherent mean; no displacement sweep, growth/decay or latent-prior inference.',
            'Support and unavailable outcomes retained; Gaussian8 smoothing distortion and estimation residual remain separate.',
            'Rainfall is centred before transport, with zero-rainfall placement fill; clipping and spectral changes retained per block.',
            'The 10-km buffer is already satisfied on complete-kernel common support; it supplies no independent boundary contrast.',
            'Calibration bootstrap holds the CV loss and gain policy fixed; no unique physical-kernel identification.'])
    atomic_json(out/'calibration_bootstrap.json',serial(calibration))
    atomic_json(out/'summary.json',serial(summary))
    figures(out,summary,fields)
    return summary


def figures(out,summary,fields):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    c=json.loads((Path(out).parent/'experiment.json').read_text())
    amplitudes=c['amplitudes']
    representative=min(amplitudes,key=lambda a:abs(a-1.))
    reference=np.asarray(c['sources']['sd_reference_m_s'])
    def amplitude_label(a):
        sd=reference*a
        return f'SD {sd[0]:g} m/s' if np.allclose(sd,sd[0]) else f'SD × {a:g}'
    environments=sorted({r['environment'] for r in summary['conditions']})
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained',sharey=True)
    for ax,e in zip(axes,environments):
        for i,amp in enumerate(amplitudes):
            marker=['o','s','^'][i%3];offset=(i-(len(amplitudes)-1)/2)*.035
            rows=[r for r in summary['conditions'] if r['environment']==e and r['amplitude']==amp and r['D']['mean'] is not None]
            x=np.array([r['beta'] for r in rows])+offset
            y=np.array([r['D']['mean'] for r in rows]);lo=np.array([r['D']['lower'] for r in rows]);hi=np.array([r['D']['upper'] for r in rows])
            ax.errorbar(x,y,yerr=np.array([y-lo,hi-y]),fmt=marker,color='black',mfc='white' if i==0 else 'black',label=amplitude_label(amp))
        ax.axhline(.05,color='.5',ls='--');ax.axhline(0,color='.7',lw=.5)
        ax.set(xlabel='Prescribed beta',title=f'Transfer environment {e}')
    axes[0].set_ylabel('(MSE Gaussian8 − calibrated) / truth variance');axes[-1].legend(fontsize=8)
    caption='Equal-component paired Gaussian8 versus frozen development-calibrated Gaussian loss, with 95% member-block bootstrap intervals. Dashed line: proposed 0.05 engineering margin. Support status in summary governs interpretation; unsupported curves do not establish adequacy.'
    save_figure(fig,'transfer_adequacy',out,caption)
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained')
    for ax,e in zip(axes,environments):
        for i,amp in enumerate(amplitudes):
            style=['-','--',':'][i%3]
            rows=[r for r in summary['conditions'] if r['environment']==e and r['amplitude']==amp]
            for beta,shade in [(2.3,'.15'),(2.7,'.45'),(3.1,'.7')]:
                r=next(r for r in rows if r['beta']==beta)
                vals=[r['profiles'][f'gaussian_{w:g}'] for w in WIDTHS]
                ax.plot(WIDTHS,vals,style,color=shade,label=f'β {beta:g}, {amplitude_label(amp)}')
        ax.set(xlabel='Gaussian sigma (km)',ylabel='Residual MSE / truth variance',title=f'Environment {e}')
    axes[-1].legend(fontsize=6)
    save_figure(fig,'heldout_width_profiles',out,'Held-out unit-gain Gaussian width profiles on identical eligible observations. Descriptive only: no replacement is selected from transfer truth.')
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained')
    for ax,e in zip(axes,environments):
        for key,style,label in [('mse_e','-','Total LK error'),('mse_d','--','Smoothing distortion'),
                               ('mse_r',':','Estimation residual'),('cross_dr','-.','Signed cross term')]:
            values=[]
            for beta in [2.3,2.7,3.1]:
                rows=[r for r in fields if r['environment']==e and r['beta']==beta and r['amplitude']==representative and 'budgets' in r]
                values.append(np.mean([np.mean(r['budgets']['gaussian_8'][key]/r['variance_truth']) for r in rows]) if rows else np.nan)
            ax.plot([2.3,2.7,3.1],values,style,color='black',label=label)
        ax.set(xlabel='Prescribed beta',ylabel='Second moment / truth variance',title=f'Environment {e}')
    axes[-1].legend(fontsize=6)
    save_figure(fig,'signed_error_budget',out,f'Equal-field/component Gaussian8 signed error budgets at {amplitude_label(representative)}. Total error equals distortion plus residual plus signed cross term. These quantities retain physical dependence; no independence assumption is made.')
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained')
    midpoint=(EDGES[:-1]+EDGES[1:])/2
    for ax,e in zip(axes,environments):
        condition=next(r for r in summary['conditions'] if r['environment']==e and r['beta']==2.7 and r['amplitude']==representative)
        for key,style,label in [('t','-','Sampled truth'),('p','--','Gaussian8 prediction'),('y',':','LK'),('r','-.','Residual')]:
            curve=condition['gaussian8_normalized_curves'].get(key)
            if curve:
                value=np.asarray(curve['mean']).mean(axis=0)
                ax.plot(midpoint[FIT_BINS],value[FIT_BINS],style,color='black',label=label)
        ax.set(xlabel='Separation (km)',ylabel='Semivariance / truth variance',title=f'Environment {e}')
    axes[-1].legend(fontsize=6)
    save_figure(fig,'sparse_spatial_structure',out,f'Matched-location physical semivariograms normalized by the same full-grid truth component variance, shown at beta 2.7 and {amplitude_label(representative)}. Formal claims require the condition support checks; all component curves and member-bootstrap intervals are in the summary.')
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained')
    for ax,e in zip(axes,environments):
        for key,style,label in [('cov_rt','-','Cov(residual, truth)'),('cov_rp','--','Cov(residual, prediction)'),('cov_dr',':','Cov(distortion, residual)')]:
            values=[]
            for beta in [2.3,2.7,3.1]:
                rows=[r for r in fields if r['environment']==e and r['beta']==beta and r['amplitude']==representative and 'budgets' in r]
                values.append(np.mean([np.mean(r['budgets']['gaussian_8'][key]/r['variance_truth']) for r in rows]) if rows else np.nan)
            ax.plot([2.3,2.7,3.1],values,style,color='black',label=label)
        ax.axhline(0,color='.7',lw=.5)
        ax.set(xlabel='Prescribed beta',ylabel='Covariance / truth variance',title=f'Environment {e}')
    axes[-1].legend(fontsize=6)
    save_figure(fig,'residual_dependence',out,f'Equal-field/component centred residual-dependence summaries at {amplitude_label(representative)}. Full U/V cross covariance, directional curves and development-defined rainfall/gradient bins are retained in per-field scores.')
    fig,axes=plt.subplots(1,3,figsize=(10,3.4),layout='constrained')
    for ax,e in zip(axes,environments):
        for quantile,style,label in [(2,'-','P95'),(3,'--','P99'),(4,':','Maximum')]:
            values=[]
            for beta in [2.3,2.7,3.1]:
                rows=[r for r in fields if r['environment']==e and r['beta']==beta and r['amplitude']==representative and 'budgets' in r]
                values.append(np.median([np.mean(r['budgets']['gaussian_8']['absolute_residual_quantiles'][quantile]) for r in rows]) if rows else np.nan)
            ax.plot([2.3,2.7,3.1],values,style,color='black',label=label)
        ax.set(xlabel='Prescribed beta',ylabel='Median field residual-tail statistic (m/s)',title=f'Environment {e}')
    axes[-1].legend(fontsize=6)
    save_figure(fig,'residual_tails',out,f'Medians across supported fields of each field\'s equal-component absolute-residual P95, P99 and maximum, at {amplitude_label(representative)}. These are field-level tail summaries, not pooled-vector quantiles or independent observations; no trimming is applied.')


def save_figure(fig,name,out,caption):
    import matplotlib.pyplot as plt
    fig.savefig(out/f'{name}.pdf');fig.savefig(out/f'{name}.png',dpi=400);plt.close(fig)
    (out/f'{name}_caption.txt').write_text(caption+'\n')
    atomic_json(out/f'{name}_provenance.json',dict(summary_sha256=checksum(out/'summary.json'),
                analysis_source_sha256=checksum(__file__),model_sha256=checksum(out/'development_model.json')))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['fit','report']);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();result=fit(args.output) if args.command=='fit' else report(args.output)
    print(json.dumps(serial(result),indent=2))


if __name__=='__main__':
    main()
