"""Paired direct-250km sampling and LK structure-function attribution.

Files only. Full transport-map truth supplies a common variance denominator.
Independent member blocks, rather than vector pairs, quantify uncertainty.
"""
from .provenance import ensure_writable
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import argparse
import inspect
import json
import shutil
import time
import cv2
import numpy as np
from scipy.spatial.distance import pdist
from pysteps_param.advection.sparse import extract_sparse_vectors
from .cases_io import atomic_json
from .lk_variograms import clean
from .synthetic_lk import ROOT, load_generator, sample, forward_displacement
from .validate_motion_generator import geometry, ordinary_s2
from .spatial_structure import EDGES

ARCHIVE=Path.home()/'data/alan/psteps_advect_data/runs/paper/synthetic_lk/direct250_sampling_v1'
SOURCE=Path.home()/'data/alan/psteps_advect_data/runs/lk_inverse/q2_chi30_v1'
KINDS=['dense_truth','uniform_truth','sampled_truth','lk','error','cross']


def sparse_curves(xy,truth,estimate,scale,minimum_vectors=20,minimum_pairs=30):
    """Component S2 and exact LK-minus-truth increment decomposition.

    Common full-domain truth SD preserves additivity; self-normalised curves
    are returned separately and have no additive error interpretation.
    """
    # OpenCV supplies float32 vectors. Cast before differencing so cancellation
    # in the exact increment identity is limited by float64 arithmetic.
    xy=np.asarray(xy,float);truth=np.asarray(truth,float);estimate=np.asarray(estimate,float)
    nbin=len(EDGES)-1
    if len(xy)<minimum_vectors:
        return np.full((4,2,nbin),np.nan),np.full((2,2,nbin),np.nan),np.zeros(nbin,int)
    distance=pdist(xy);counts=np.histogram(distance,EDGES)[0]
    def average(values):
        total=np.histogram(distance,EDGES,weights=values)[0]
        return np.divide(total,counts,out=np.full(nbin,np.nan),where=counts>=minimum_pairs)
    common=[];own=[]
    for c in range(2):
        i,j=np.triu_indices(len(xy),1)
        t=truth[:,c];l=estimate[:,c];dt=t[j]-t[i];dl=l[j]-l[i];de=dl-dt
        common.append([average(dt**2)/scale[c]**2,average(dl**2)/scale[c]**2,
                       average(de**2)/scale[c]**2,2*average(dt*de)/scale[c]**2])
        own.append([average(dt**2)/t.var() if t.var()>0 else np.full(nbin,np.nan),
                    average(dl**2)/l.var() if l.var()>0 else np.full(nbin,np.nan)])
    return np.array(common).transpose(1,0,2),np.array(own).transpose(1,0,2),counts


def curve_error_decomposition(dense,sampled,lk):
    """Exact pointwise squared error, including its signed cross contribution."""
    a=sampled-dense;b=lk-sampled
    return np.array([a*a,b*b,2*a*b,(a+b)**2])


def config():
    previous=json.loads((SOURCE/'experiment.json').read_text());base=previous['base']
    return dict(schema_version=1,members=32,betas=[2.3,2.7,3.1],master_seed=2026112303,
        base=base,source=str(SOURCE),generator_sha256=base['generator_sha256'],
        chi30=previous['chi30_targets']['middle'],conditions=['transport_only','evolving'],
        shape=[250,250],pixel_size_km=1.,minimum_vectors=20,minimum_pairs=30,
        design='Direct250km periodic motion padded periodically onto unchanged1000km rainfall parent; central250km equals original motion. Paired rain/motion streams across beta and conditions;32 independent member blocks. Operational31pixel/maxLevel3 accepted LK tracks; shared truth-valid locations for truth and LK. No DB writes.',
        normalisation='Primary: each component uses the full-grid finite-interval transport-truth population SD for every curve. Secondary: each sparse population has its own component SD.',
        packages={k:version(k) for k in ['numpy','scipy','pysteps','pysteps-param','opencv-python']})


def generate(arguments):
    out,c,beta,member=arguments;out=Path(out);key=f'b{beta:.1f}_m{member:03d}'
    path=out/'members'/f'{key}.npz';record=path.with_suffix('.json')
    if path.exists() and record.exists():
        r=json.loads(record.read_text())
        if sha256(path.read_bytes()).hexdigest()!=r['sha256']:raise ValueError('Member hash changed')
        return key
    started=time.monotonic();cv2.setNumThreads(1)
    g=load_generator(out/'stochastic_event_frozen.py',c['generator_sha256']);base=c['base']
    model=g.parse_event_model(base['model'],base['domain'],base['cascade'])
    if (model.parent_rows,model.parent_cols)!=(1000,1000):raise ValueError('Rain parent changed')
    params=g.prepare_rain_parameters(base['rain_parameters'],model,target_x30=c['chi30'])
    seeds=np.random.SeedSequence([c['master_seed'],member]).generate_state(3).tolist()
    rain_rng=np.random.default_rng(seeds[0]);motion_rng=np.random.default_rng(seeds[1]);random_rng=np.random.default_rng(seeds[2])
    mu=base['motion']['mean_velocity_m_s'];sd=base['motion']['stdev_velocity_m_s']
    motion=np.array([g.generate_power_law_gaussian_field((250,250),beta,mu[i],sd[i],motion_rng) for i in range(2)])
    # Periodic extension is a transport halo only, not a new larger-domain draw.
    parent=np.pad(motion,((0,0),(375,375),(375,375)),mode='wrap')
    assert np.array_equal(parent[:,375:625,375:625],motion)
    factor=model.timestep_seconds/model.pixel_size_m;flow=parent*factor
    band=g.filter_gaussian((1000,1000),model.cascade_levels)
    history=[]
    for _ in range(model.ar_order):
        current=g._new_rain_field(model,params,rain_rng)
        history.insert(0,g.decomposition_fft(current,band,compute_stats=True,normalize=True))
    for _ in range(model.burn_in_timesteps):
        current,nxt=g._advance_rain(model,params,history,flow,band,rain_rng)
        history=[nxt]+history[:model.ar_order-1]
    evolving,_=g._advance_rain(model,params,history,flow,band,rain_rng)
    transported,backward=g.extrapolation.get_method('semilagrangian')(current,flow,1,outval=-.1,return_displacement=True)
    crop=(model.row_slice,model.column_slice);before=current[crop];after=[transported[0][crop],evolving[crop]]
    yy,xx=np.indices((250,250));local=np.column_stack([xx.ravel(),yy.ravel()]).astype(float);offset=np.array([375.,375.])
    displacement,residual=forward_displacement(backward,local+offset)
    if residual.max()>1e-4:raise ValueError('Dense numerical transport inversion failed')
    dense=displacement.T.reshape(2,250,250)/factor;scale=dense.reshape(2,-1).std(1)
    geom=geometry(250)
    full=np.array([ordinary_s2((a-a.mean())/s,geom) for a,s in zip(dense,scale)])
    # Shape: condition,kind,component,bin. Keep components until final averaging.
    curves=np.full((2,len(KINDS),2,len(EDGES)-1),np.nan);own=np.full((2,2,2,len(EDGES)-1),np.nan)
    outputs=dict(prescribed_velocity=motion.astype('f4'),transport_velocity=dense.astype('f4'),before_dbr=before.astype('f4'),
                 after_dbr=np.array(after,dtype='f4'),seeds=np.array(seeds),truth_sd=scale)
    metrics=[];identities=[]
    for condition,image in enumerate(after):
        result=extract_sparse_vectors(np.stack([before,image]),parameters=deepcopy(base['tracking_parameters']))
        xy=result.xy[~result.outlier_mask];lk=result.uv[~result.outlier_mask]/factor
        delta,res=forward_displacement(backward,xy+offset);valid=res<1e-4
        xy=xy[valid];lk=lk[valid];truth=delta[valid]/factor
        matched,self_scaled,counts=sparse_curves(xy,truth,lk,scale)
        # Match the vector count, use independent uniform coordinates. This is a
        # geometry control, not a second independently generated motion field.
        uniform_xy=random_rng.uniform(0,249,(len(xy),2))
        uniform_delta,uniform_res=forward_displacement(backward,uniform_xy+offset)
        if np.any(uniform_res>=1e-4):raise ValueError('Uniform truth inversion failed')
        uniform=uniform_delta/factor
        uniform_curves,_,uniform_counts=sparse_curves(uniform_xy,uniform,uniform,scale)
        curves[condition]=np.array([full,uniform_curves[0],*matched])
        own[condition]=self_scaled
        residual_identity=matched[1]-matched[0]-matched[2]-matched[3]
        identities.append(float(np.nanmax(abs(residual_identity))) if np.isfinite(residual_identity).any() else None)
        prefix=c['conditions'][condition]
        outputs.update({prefix+'_xy':xy,prefix+'_lk':lk,prefix+'_truth':truth,prefix+'_counts':counts,
                        prefix+'_uniform_xy':uniform_xy,prefix+'_uniform_truth':uniform,prefix+'_uniform_counts':uniform_counts})
        metrics.append(dict(condition=prefix,detected=len(result.detected_xy),tracked=len(result.xy),accepted=len(valid),
            truth_valid=int(valid.sum()),truth_invalid=int((~valid).sum()),war=float(np.mean(before>=0)),
            rmse_vs_transport_m_s=float(np.sqrt(np.mean((lk-truth)**2))) if len(xy) else None))
    outputs.update(curves=curves,own_curves=own)
    temp=path.with_suffix('.tmp')
    with temp.open('wb') as f:np.savez_compressed(f,**outputs)
    temp.replace(path)
    report=dict(beta=beta,member=member,metrics=metrics,max_increment_identity_error=identities,
        max_dense_inverse_residual_pixels=float(residual.max()),seconds=time.monotonic()-started,
        sha256=sha256(path.read_bytes()).hexdigest())
    atomic_json(record,clean(report));return key


def run(out,workers=2,limit=None):
    ensure_writable(out)
    if not out.exists():
        out.mkdir(parents=True);(out/'members').mkdir();c=config();atomic_json(out/'experiment.json',c)
        shutil.copy2(SOURCE/'stochastic_event_frozen.py',out/'stochastic_event_frozen.py')
    c=json.loads((out/'experiment.json').read_text())
    # A completed member belongs to exactly one frozen execution context.
    import pysteps_param.advection._sparse_lk as sparse_module
    import pysteps.tracking.lucaskanade as lk_module
    from pysteps_param import gen_calibrated_stoch_field
    sources=[Path(__file__),Path(inspect.getsourcefile(sparse_module)),Path(inspect.getsourcefile(lk_module)),
             Path(inspect.getsourcefile(gen_calibrated_stoch_field)),Path(inspect.getsourcefile(forward_displacement)),
             Path(inspect.getsourcefile(ordinary_s2)),out/'stochastic_event_frozen.py']
    identity={str(p):sha256(p.read_bytes()).hexdigest() for p in sources}
    execution=out/'execution.json'
    context=dict(sources=identity,config_sha256=sha256((out/'experiment.json').read_bytes()).hexdigest())
    if execution.exists() and json.loads(execution.read_text())!=context:raise ValueError('Sources/configuration changed; use new archive')
    atomic_json(execution,context)
    snapshots=out/'source';snapshots.mkdir(exist_ok=True)
    for p in sources:shutil.copy2(p,snapshots/p.name)
    jobs=[(str(out),c,b,m) for b in c['betas'] for m in range(c['members'])]
    if limit is not None:jobs=jobs[:limit]
    atomic_json(out/'status.json',dict(status='running',requested=len(jobs),total=len(c['betas'])*c['members']))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,f in enumerate(as_completed([pool.submit(generate,j) for j in jobs]),1):
            print(f'{f.result()} complete ({i}/{len(jobs)})',flush=True)
            atomic_json(out/'status.json',dict(status='running',completed=i,requested=len(jobs)))
    if limit is None:analyse(out)


def statistics(curves):
    """Equal-member, equal-component paired diagnostics at each separation."""
    # Input member, kind, component, bin. No vector-pair bootstrap.
    values=curves.mean(2);d,r,t,l=values[:,:4].transpose(1,0,2)
    valid=np.isfinite(d)&np.isfinite(t)&np.isfinite(l)&(d>0)&(t>0)&(l>0)
    def stats(a):
        a=np.where(valid,a,np.nan)
        return dict(mean=np.nanmean(a,axis=0),sd=np.nanstd(a,axis=0,ddof=1),
                    quantiles=np.nanquantile(a,[.025,.5,.975],axis=0),count=np.isfinite(a).sum(0))
    errors=curve_error_decomposition(d,t,l)
    return dict(curves=[stats(v) for v in [d,r,t,l]],sampling_ratio=stats(t/d),lk_ratio=stats(l/t),total_ratio=stats(l/d),
        uniform_ratio=stats(r/d),mse_terms=np.nanmean(np.where(valid[None,:,:],errors,np.nan),axis=1),
        bias_sampling=np.nanmean(np.where(valid,t-d,np.nan),axis=0),
        bias_lk=np.nanmean(np.where(valid,l-t,np.nan),axis=0),
        increment_error=np.nanmean(values[:,4],axis=0),increment_cross=np.nanmean(values[:,5],axis=0))


def analyse(out):
    ensure_writable(out)
    c=json.loads((out/'experiment.json').read_text());groups={};records={};checksums={}
    for beta in c['betas']:
        rows=[];own=[];group_records=[]
        for member in range(c['members']):
            path=out/'members'/f'b{beta:.1f}_m{member:03d}.npz';record=json.loads(path.with_suffix('.json').read_text())
            if sha256(path.read_bytes()).hexdigest()!=record['sha256']:raise ValueError('Member checksum mismatch')
            checksums[path.name]=record['sha256'];group_records.append(record)
            with np.load(path,allow_pickle=False) as z:rows.append(z['curves']);own.append(z['own_curves'])
        groups[beta]=(np.array(rows),np.array(own));records[beta]=group_records
    summary=dict(config=c,results={},members_per_beta=c['members'],independent_member_blocks=c['members'],
                 generated_image_pairs=len(checksums)*2)
    cached={}
    for beta,(curves,own) in groups.items():
        for ci,condition in enumerate(c['conditions']):
            key=f'b{beta:.1f}_{condition}';s=statistics(curves[:,ci])
            dense_per_member=curves[:,ci,0].mean(1)
            s['self_normalised_ratio']=np.nanmean(own[:,ci].mean(2)/dense_per_member[:,None,:],axis=0)
            s['scale_ranges']={}
            for lo,hi in [(5,30),(30,100)]:
                mask=(EDGES[:-1]>=lo)&(EDGES[1:]<=hi)
                v=curves[:,ci,:4].mean(2);d,r,t,l=v.transpose(1,0,2)
                s['scale_ranges'][f'{lo}-{hi}']=dict(
                    median_sampling_ratio=float(np.nanmedian(t[:,mask]/d[:,mask])),
                    median_uniform_ratio=float(np.nanmedian(r[:,mask]/d[:,mask])),
                    median_total_ratio=float(np.nanmedian(l[:,mask]/d[:,mask])),
                    sampling_log_rmse=float(np.sqrt(np.nanmean(np.log(t[:,mask]/d[:,mask])**2))),
                    lk_log_rmse=float(np.sqrt(np.nanmean(np.log(l[:,mask]/t[:,mask])**2))),
                    total_log_rmse=float(np.sqrt(np.nanmean(np.log(l[:,mask]/d[:,mask])**2))),
                    mse_sampling=float(np.nanmean(s['mse_terms'][0,mask])),mse_lk=float(np.nanmean(s['mse_terms'][1,mask])),
                    mse_cross=float(np.nanmean(s['mse_terms'][2,mask])),mse_total=float(np.nanmean(s['mse_terms'][3,mask])))
            summary['results'][key]=s;cached[key]=curves[:,ci]
    reports=[r for a in records.values() for r in a]
    summary['max_increment_identity_error']=max(x for r in reports for x in r['max_increment_identity_error'] if x is not None)
    summary['max_mse_decomposition_error']=max(float(np.nanmax(abs(np.sum(s['mse_terms'][:3],axis=0)-s['mse_terms'][3]))) for s in summary['results'].values())
    summary['tracking']={f'b{beta:.1f}':{condition:dict(
        vectors_min=min(r['metrics'][ci]['truth_valid'] for r in rows),vectors_median=float(np.median([r['metrics'][ci]['truth_valid'] for r in rows])),
        vectors_max=max(r['metrics'][ci]['truth_valid'] for r in rows),truth_invalid=sum(r['metrics'][ci]['truth_invalid'] for r in rows),
        median_rmse_m_s=float(np.median([r['metrics'][ci]['rmse_vs_transport_m_s'] for r in rows])))
        for ci,condition in enumerate(c['conditions'])} for beta,rows in records.items()}
    atomic_json(out/'summary.json',clean(summary));np.savez_compressed(out/'paired_curves.npz',**cached)
    atomic_json(out/'analysis_provenance.json',dict(source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),members=checksums))
    figures(out,summary)
    atomic_json(out/'status.json',dict(status='complete',members=len(checksums),image_pairs=summary['generated_image_pairs']))
    print('Paired attribution analysis complete',flush=True)


def figures(out,summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    h=(EDGES[:-1]+EDGES[1:])/2
    fig,axes=plt.subplots(3,2,figsize=(7.2,7.7),sharex=True,layout='constrained')
    for ci,condition in enumerate(summary['config']['conditions']):
        s=summary['results'][f'b2.7_{condition}']
        styles=[('-', 'black','Full grid'),(':','.5','Uniform support'),('--','.35','LK support: truth'),('-.','black','LK estimates')]
        for v,(ls,color,label) in zip(s['curves'],styles):
            axes[0,ci].loglog(h,v['mean'],ls=ls,color=color,label=label)
        for key,ls,color,label in [('sampling_ratio','--','.4','Sampling'),('total_ratio','-','black','Sampling + LK')]:
            v=s[key];axes[1,ci].semilogx(h,v['mean'],ls=ls,color=color,label=label)
            axes[1,ci].fill_between(h,v['quantiles'][0],v['quantiles'][2],color=color,alpha=.12)
        axes[1,ci].axhline(1,color='.6',lw=.6)
        terms=s['mse_terms']
        for v,ls,color,label in zip(terms,['--',':','-.','-'],['.4','.2','.6','black'],['Sampling','LK increment','Cross term','Total']):
            axes[2,ci].semilogx(h,v,ls=ls,color=color,label=label)
        axes[2,ci].axhline(0,color='.6',lw=.6)
        axes[0,ci].set_title(['Transport only','With rainfall evolution'][ci]);axes[2,ci].set_xlabel('Separation (km)')
        for ax in axes[:,ci]:ax.set_xlim(5,100);ax.grid(alpha=.15)
    for row,text in enumerate(['Standardised $S_2(h)$','Ratio to full-grid truth','Mean squared curve error']):axes[row,0].set_ylabel(text)
    for row in range(3):axes[row,0].legend(frameon=False,fontsize=7)
    save(fig,'lk_sampling_attribution',out,summary)
    fig,axes=plt.subplots(2,3,figsize=(9,5.6),sharex=True,layout='constrained')
    for bi,beta in enumerate(summary['config']['betas']):
        for ci,condition in enumerate(summary['config']['conditions']):
            s=summary['results'][f'b{beta:.1f}_{condition}'];ax=axes[ci,bi]
            for ratio,ls,color,label in [('sampling_ratio','--','.4','Sampling'),('total_ratio','-','black','Sampling + LK')]:
                ax.semilogx(h,s[ratio]['mean'],ls=ls,color=color,label=label)
            own=np.array(s['self_normalised_ratio'])
            ax.semilogx(h,own[0],ls=':',color='.4',label='Sampling: own SD')
            ax.semilogx(h,own[1],ls='-.',color='black',label='LK: own SD')
            ax.axhline(1,color='.6',lw=.6);ax.set_xlim(5,100);ax.grid(alpha=.15)
            if ci==0:ax.set_title(r'$\beta=$'+str(beta))
            else:ax.set_xlabel('Separation (km)')
        axes[0,0].set_ylabel('Transport: ratio to truth');axes[1,0].set_ylabel('Evolution: ratio to truth')
    axes[0,0].legend(frameon=False,fontsize=7)
    save(fig,'lk_sampling_sensitivity',out,summary)


def save(fig,name,out,summary):
    import matplotlib.pyplot as plt
    for ext in ['pdf','png']:fig.savefig(ROOT/'figs'/f'{name}.{ext}',dpi=400)
    plt.close(fig)
    atomic_json(ROOT/'figs'/f'{name}_provenance.json',dict(archive=str(out),
        summary_sha256=sha256((out/'summary.json').read_bytes()).hexdigest(),
        analysis_sha256=sha256(Path(__file__).read_bytes()).hexdigest()))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--limit',type=int);p.add_argument('--analyse-only',action='store_true')
    a=p.parse_args();analyse(a.archive) if a.analyse_only else run(a.archive,a.workers,a.limit)

if __name__=='__main__':main()
