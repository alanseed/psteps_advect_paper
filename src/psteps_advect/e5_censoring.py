"""Fixed 5% vector-residual censoring and uncensored tail reporting for E5."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

import numpy as np
from .cases_io import atomic_json
from .e2_sources import checksum, serial
from .e2_experiment import checkpoint
from .e2_numerics import paired_budget
from .e5_evolution import validate


def score(truth,prediction,observed,minimum=20):
    """Remove ceil(N/20) largest residual norms; stable index breaks exact ties.

    All inputs are already accepted and Gaussian8-supported. A shared vector
    mask applies to U/V. Rank censoring is conditional on known synthetic truth,
    not a new LK acceptance rule. Keep ordinary scores and all tail diagnostics.
    """
    t,p,y=[np.asarray(a,float) for a in (truth,prediction,observed)]
    if t.ndim!=2 or t.shape[1]!=2 or t.shape!=p.shape or t.shape!=y.shape:
        raise ValueError('Co-located N x 2 truth, prediction and observation required')
    if not all(np.isfinite(a).all() for a in (t,p,y)):
        raise ValueError('Residual ranking requires finite eligible inputs')
    n=len(t);norm=np.linalg.norm(y-p,axis=1);order=np.argsort(norm,kind='stable')
    drop=(n+19)//20
    keep=np.zeros(n,bool);keep[order[:n-drop]]=True
    energy=np.sum((y-p)**2,axis=1);total=float(energy.sum())
    result=dict(n_eligible=n,n_retained=int(keep.sum()),n_excluded=drop,
        excluded_fraction=float(drop/n) if n else None,
        raw_vector_residual_quantiles=np.quantile(norm,[.5,.9,.95,.99,1.]) if n else None,
        raw_component_absolute_residual_quantiles=np.quantile(abs(y-p),[.5,.9,.95,.99,1.],axis=0) if n else None,
        retained_max_norm_m_s=float(norm[keep].max()) if keep.any() else None,
        excluded_min_norm_m_s=float(norm[~keep].min()) if drop else None,
        removed_residual_energy_fraction=float(energy[~keep].sum()/total) if total>0 else 0. if n else None,
        residual_p99_over_p50=float(np.quantile(norm,.99)/np.quantile(norm,.5)) if n and np.quantile(norm,.5)>0 else None)
    for name,mask in [('ordinary',np.ones(n,bool)),('censored95',keep)]:
        selected=int(mask.sum())
        if selected<minimum:
            result[name]=dict(status='insufficient_support',n=selected,mse=None,rmse=None)
            continue
        budget=paired_budget(t[mask],p[mask],y[mask])
        mse=np.asarray(budget['mse_r'])
        result[name]=dict(status='scorable',n=selected,component_mse=mse,
            component_rmse=np.sqrt(mse),mse=float(mse.mean()),rmse=float(np.sqrt(mse.mean())),budget=budget)
    return serial(result),keep


def interval(values):
    a=np.asarray(values,float)
    if not np.isfinite(a).any():return dict(lower=None,upper=None)
    return dict(lower=float(np.nanquantile(a,.025)),upper=float(np.nanquantile(a,.975)))


def pair_summary(rows,draws,metric):
    """Paired block bootstrap, then derive RMSE from averaged component MSE."""
    a=np.array([r['transport'][metric]['mse'] if r['transport'][metric]['mse'] is not None else np.nan for r in rows])
    b=np.array([r['evolving'][metric]['mse'] if r['evolving'][metric]['mse'] is not None else np.nan for r in rows])
    paired=np.isfinite(a)&np.isfinite(b);a[~paired]=np.nan;b[~paired]=np.nan
    def average(z):
        count=np.isfinite(z).sum(axis=-1)
        return np.divide(np.nansum(z,axis=-1),count,out=np.full(count.shape,np.nan),where=count>0)
    ma=float(average(a));mb=float(average(b))
    ba=average(a[draws]);bb=average(b[draws])
    if not paired.any():ma=mb=None
    result=dict(paired_blocks=int(paired.sum()),transport_mse=ma,evolving_mse=mb,
        transport_rmse=None if ma is None else float(np.sqrt(ma)),
        evolving_rmse=None if mb is None else float(np.sqrt(mb)),
        delta_mse=None if ma is None else mb-ma,
        delta_rmse=None if ma is None else float(np.sqrt(mb)-np.sqrt(ma)),
        delta_mse_interval=interval(bb-ba),delta_rmse_interval=interval(np.sqrt(bb)-np.sqrt(ba)))
    return result,(ba,bb)


def analyse(output,name='analysis_censored95_v1'):
    output=Path(output);c=validate(output);folder=output/name
    if Path(name).name!=name:raise ValueError('Analysis name must be one directory name')
    if folder.exists():raise ValueError('Censoring analysis is immutable; choose a new version name')
    verification=json.loads((output/'verification.json').read_text())
    if not verification['passed']:raise ValueError('A completed numerical audit is required')
    input_hashes={};fields={};masks={};pairs=defaultdict(dict)
    for source in c['inputs']:
        for rate in c['rates']:
            for condition in ['transport','evolving']:
                key=source['key']+f'_{rate}_{condition}';record=checkpoint(output,key)
                if record is None:raise ValueError('Incomplete E5 archive')
                path=output/'pairs'/f'{key}.npz'
                with np.load(path) as z:
                    use=z['gaussian8_eligible'];ix=np.flatnonzero(use)
                    result,keep=score(z['predictions'][0,use],z['predictions'][3,use],z['velocity_m_s'][use])
                    mask=np.zeros(len(use),bool);mask[ix[keep]]=True;masks[key]=mask
                input_hashes[key]=dict(payload_sha256=record['payload_sha256'],record_sha256=checksum(path.with_suffix('.json')))
                fields[key]=dict(key=key,environment=record['job']['environment'],block=record['job']['block'],
                    beta=record['beta'],amplitude=record['amplitude'],rate=rate,condition=condition,**result)
                pairs[(source['key'],rate)][condition]=result
    folder.mkdir()
    policy=dict(excluded_rank_fraction=.05,rank='Gaussian8 vector residual Euclidean norm within each field',
        number_excluded='ceil(N/20), with stable original track index for ties',shared_uv_mask=True,
        threshold_population='unchanged accepted Gaussian8-specific eligible vectors',minimum_retained_vectors=20,
        mean_weights='vectors within field; components equally; blocks within condition; conditions/environments equally',
        rmse='square root of the corresponding averaged equal-component MSE',
        purpose='Central-performance diagnostic alongside ordinary scores and uncensored tail response; not an operational classifier',
        forward_model='Gaussian8, unit gain; no refit',spatial_variograms='original untrimmed spatial diagnostics retained')
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),time_zone='UTC',policy=policy,
        experiment_sha256=checksum(output/'experiment.json'),verification_sha256=checksum(output/'verification.json'),
        ordinary_summary_sha256=checksum(output/'summary.json'),source_sha256=checksum(__file__),inputs=input_hashes,
        domain_km=c['domain'],burn_in_updates=c['burn_in_updates'])
    atomic_json(folder/'analysis_manifest.json',serial(manifest));shutil.copyfile(__file__,folder/'analysis_source.py')
    atomic_json(folder/'per_field_scores.json',serial(list(fields.values())))
    np.savez_compressed(folder/'retained_track_masks.npz',**masks)
    rng=np.random.default_rng(2026112608);draws={}
    for e in sorted({j['environment'] for j in c['jobs']}):
        blocks=sorted(j['block'] for j in c['jobs'] if j['environment']==e)
        draws[e]=rng.integers(0,len(blocks),(1000,len(blocks)))
    groups=defaultdict(list)
    for (key,rate),pair in pairs.items():
        f=fields[key+f'_{rate}_transport'];groups[(f['environment'],f['beta'],f['amplitude'],rate)].append((f['block'],pair))
    summaries=[];bootstraps={}
    for (e,beta,amp,rate),members in sorted(groups.items()):
        ordered=[r for block,r in sorted(members)]
        row=dict(environment=e,beta=beta,amplitude=amp,rate=rate,blocks=len(ordered))
        for metric in ['ordinary','censored95']:
            row[metric],boot=pair_summary(ordered,draws[e],metric)
            bootstraps[(e,beta,amp,rate,metric)]=boot
        summaries.append(row)
    aggregate=[]
    for rate in c['rates']:
        row=dict(rate=rate)
        for metric in ['ordinary','censored95']:
            condition_rows=[r[metric] for r in summaries if r['rate']==rate and r[metric]['transport_mse'] is not None]
            ba=np.array([boot[0] for key,boot in bootstraps.items() if key[3:]==(rate,metric)])
            bb=np.array([boot[1] for key,boot in bootstraps.items() if key[3:]==(rate,metric)])
            a=np.mean([r['transport_mse'] for r in condition_rows]) if condition_rows else None
            b=np.mean([r['evolving_mse'] for r in condition_rows]) if condition_rows else None
            x=np.nanmean(ba,axis=0);y=np.nanmean(bb,axis=0)
            row[metric]=dict(transport_mse=a,evolving_mse=b,transport_rmse=None if a is None else float(np.sqrt(a)),
                evolving_rmse=None if b is None else float(np.sqrt(b)),delta_mse=None if a is None else b-a,
                delta_rmse=None if a is None else float(np.sqrt(b)-np.sqrt(a)),
                delta_mse_interval=interval(y-x),delta_rmse_interval=interval(np.sqrt(y)-np.sqrt(x)))
        for condition in ['transport','evolving']:
            population=[r for r in fields.values() if r['rate']==rate and r['condition']==condition]
            tails=np.array([r['raw_vector_residual_quantiles'] for r in population if r['raw_vector_residual_quantiles'] is not None])
            row[condition+'_tails']=dict(fields=len(population),
                median_field_vector_quantiles=np.median(tails,axis=0) if len(tails) else None,
                mean_removed_energy_fraction=float(np.mean([r['removed_residual_energy_fraction'] for r in population])),
                median_p99_over_p50=float(np.median([r['residual_p99_over_p50'] for r in population if r['residual_p99_over_p50'] is not None])),
                censored_scorable=sum(r['censored95']['status']=='scorable' for r in population))
        aggregate.append(row)
    result=dict(complete=True,stage=c['stage'],pairs=len(fields),independent_blocks=len(c['jobs']),
        policy=policy,conditions=summaries,rate_summary=aggregate,
        tail_interpretation='P95/P99 and error-energy concentration retain the evolution response. Rising tail magnitude alone does not establish a heavier standardized tail. Every field has approximately 5% removed by design.')
    atomic_json(folder/'summary.json',serial(result))
    # Independently check every mask's retained count, shared U/V scores and energy identity.
    # Reverse readback reuses recent payloads in the page cache on a large archive.
    for key in reversed(fields):
        f=fields[key]
        path=output/'pairs'/f'{key}.npz'
        assert checksum(path)==input_hashes[key]['payload_sha256']
        assert checksum(path.with_suffix('.json'))==input_hashes[key]['record_sha256']
        with np.load(path) as z:
            residual=z['velocity_m_s']-z['predictions'][3];use=z['gaussian8_eligible'];keep=masks[key]
            assert not np.any(keep&~use)
            assert use.sum()-keep.sum()==(int(use.sum())+19)//20
            if keep.any() and (use&~keep).any():
                assert np.linalg.norm(residual[keep],axis=1).max()<=np.linalg.norm(residual[use&~keep],axis=1).min()
            if f['censored95']['status']=='scorable':
                actual=np.sum(residual[keep]**2,axis=0)/keep.sum()
                np.testing.assert_allclose(actual,f['censored95']['component_mse'],atol=1e-12)
                np.testing.assert_allclose(np.sqrt(actual.mean()),f['censored95']['rmse'],atol=1e-12)
            total=np.sum(residual[use]**2);removed=np.sum(residual[use&~keep]**2)
            if total>0:np.testing.assert_allclose(removed/total,f['removed_residual_energy_fraction'],atol=1e-12)
    assert checksum(__file__)==manifest['source_sha256']
    assert checksum(output/'summary.json')==manifest['ordinary_summary_sha256']
    atomic_json(folder/'verification.json',dict(passed=True,pairs=len(fields),raw_data_and_ordinary_results_unchanged=True,
        mask_counts_and_ranking=True,shared_uv_mask=True,independent_scores_and_energy=True,
        summary_sha256=checksum(folder/'summary.json')))
    figures(folder,result)
    return result


def figures(folder,summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=summary['rate_summary'];x=np.arange(len(rows))
    fig,axes=plt.subplots(1,3,figsize=(10.8,3.5),layout='constrained')
    for metric,style,label in [('ordinary','--','Ordinary'),('censored95','-','95% retained')]:
        for condition,shade in [('transport','.6'),('evolving','black')]:
            axes[0].plot(x,[r[metric][condition+'_mse'] for r in rows],style,color=shade,marker='o',label=f'{label}: {condition}')
            axes[1].plot(x,[r[metric][condition+'_rmse'] for r in rows],style,color=shade,marker='o')
    for quantile,style,label in [(2,'-','P95'),(3,'--','P99')]:
        for condition,shade in [('transport','.6'),('evolving','black')]:
            axes[2].plot(x,[r[condition+'_tails']['median_field_vector_quantiles'][quantile] for r in rows],style,color=shade,marker='o',label=f'{label}: {condition}')
    for ax in axes:ax.set(xticks=x,xticklabels=[r['rate'].capitalize() for r in rows],xlabel='Evolution rate')
    axes[0].set_yscale('log');axes[1].set_yscale('log')
    axes[0].set_ylabel('Residual MSE ((m/s)²)');axes[1].set_ylabel('Residual RMSE (m/s)')
    axes[2].set_ylabel('Median field vector residual quantile (m/s)')
    axes[0].legend(fontsize=6);axes[2].legend(fontsize=6)
    fig.suptitle(f'E5 {summary["stage"]}: central scores and uncensored tails; Gaussian8 fixed')
    fig.savefig(folder/'censoring_and_tails.pdf');fig.savefig(folder/'censoring_and_tails.png',dpi=400);plt.close(fig)
    (folder/'figure_caption.txt').write_text(f'Equal-condition/environment scores from paired supported fields. MSE and RMSE panels use logarithmic vertical scales. RMSE is the square root of averaged equal-component MSE. The right panel retains uncensored vector tails; quantiles are medians of field-level quantiles, not pooled independent vectors. {summary["independent_blocks"]} independent blocks across the environments.\n')
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.5),layout='constrained')
    for condition,shade in [('transport','.6'),('evolving','black')]:
        axes[0].plot(x,[r[condition+'_tails']['median_p99_over_p50'] for r in rows],
                     color=shade,marker='o',label=condition.capitalize())
        axes[1].plot(x,[100*r[condition+'_tails']['mean_removed_energy_fraction'] for r in rows],
                     color=shade,marker='o')
    for ax in axes:ax.set(xticks=x,xticklabels=[r['rate'].capitalize() for r in rows],xlabel='Evolution rate')
    axes[0].set_ylabel('Median field P99/P50');axes[0].legend(fontsize=8)
    axes[1].set(ylabel='Mean residual energy excluded (%)',ylim=(0,100))
    fig.suptitle(f'E5 {summary["stage"]}: relative tails and energy concentration')
    fig.savefig(folder/'tail_concentration.pdf');fig.savefig(folder/'tail_concentration.png',dpi=400);plt.close(fig)
    (folder/'tail_concentration_caption.txt').write_text(
        'P99/P50 is computed from uncensored vector-residual norms within each field before taking the median. '
        'Removed energy is the mean field fraction of squared residual norm excluded by the ceil(N/20) rank cut. '
        'These are relative tail/concentration diagnostics, not fitted tail indices or an estimate of egregious-error frequency.\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--name',default='analysis_censored95_v1');args=parser.parse_args()
    result=analyse(args.output,args.name)
    print(json.dumps(serial(result['rate_summary']),indent=2))
