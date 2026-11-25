"""File-only paired synthetic attribution of sparse LK spatial structure.

Reuse the frozen research generator explicitly; never import its DB publishers.
Each member is independent. The two conditions share their initial parent rain
field and static prescribed motion; all tracking settings share both images.
"""
from .provenance import ensure_writable
from copy import deepcopy
from hashlib import sha256
from importlib import metadata, util
from pathlib import Path
import argparse
import json
import sys
import shutil
import numpy as np
import cv2
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import pdist
from scipy.signal import fftconvolve
from pysteps_param.advection.sparse import extract_sparse_vectors
from .cases_io import atomic_json
from .lk_variograms import clean
from .cases_io import digest
from .spatial_structure import EDGES, FINE_EDGES, FINE_MID, FINE_BIN
from .lk_scaling import distance_matrix, fit_power

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = Path.home()/'data/alan/psteps_advect_data/runs/paper/synthetic_lk/window_attribution_v1'
SETTINGS = ((15,2),(31,2),(61,2),(31,3))


def load_generator(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError('Generator changed: use the archived source or create a new experiment')
    spec=util.spec_from_file_location('_bom_frozen_event_generator',path)
    module=util.module_from_spec(spec);sys.modules[spec.name]=module;spec.loader.exec_module(module)
    return module


def sample(field, xy):
    return np.column_stack([map_coordinates(f,[xy[:,1],xy[:,0]],order=1,prefilter=False,mode='nearest') for f in field])


def forward_displacement(backward, xy, tolerance=1e-4):
    """Invert renderer's destination->source map at source points.

    Unlike local velocity times dt, this matches the finite-interval numerical
    transport map used to render the image. Reject any non-converged inversion.
    This does not claim material truth for intensity growth or decay.
    """
    destination=xy.copy()+sample(-backward,xy)
    for _ in range(100):
        residual=destination+sample(backward,destination)-xy
        if np.max(np.abs(residual),initial=0)<tolerance:break
        destination-=.7*residual
    residual=np.max(np.abs(destination+sample(backward,destination)-xy),axis=1)
    return destination-xy,residual


def structure(xy, uv):
    """Shared standardised S2 plus observed within-bin separation quadrature."""
    n=len(xy); shape=len(EDGES)-1
    if n<20:return np.full(shape,np.nan),np.zeros(shape),np.zeros(len(FINE_MID))
    distances=pdist(xy);counts=np.histogram(distances,EDGES)[0]
    fine=np.histogram(distances,FINE_EDGES)[0].astype(float)
    weights=np.divide(fine,counts[FINE_BIN],out=np.zeros_like(fine),where=counts[FINE_BIN]>=30)
    curves=[]
    for component in uv.T:
        sd=component.std()
        if sd<=1e-12:curves.append(np.full(shape,np.nan));continue
        square=pdist(component[:,None])**2/sd**2
        sums=np.histogram(distances,EDGES,weights=square)[0]
        curves.append(np.divide(sums,counts,out=np.full(shape,np.nan),where=counts>=30))
    return np.mean(curves,axis=0),counts,weights


def dense_structure(field):
    """All grid pairs, no periodic wrap or interpolation, using FFT correlations."""
    _,ny,nx=field.shape
    yy,xx=np.meshgrid(np.arange(-ny+1,ny),np.arange(-nx+1,nx),indexing='ij')
    h=np.hypot(xx,yy);mask=h>0
    ones=np.ones((ny,nx));pairs=fftconvolve(ones,ones[::-1,::-1],mode='full').round()
    count=np.histogram(h[mask],EDGES,weights=pairs[mask])[0]
    fine=np.histogram(h[mask],FINE_EDGES,weights=pairs[mask])[0]
    weights=np.divide(fine,count[FINE_BIN],out=np.zeros_like(fine),where=count[FINE_BIN]>0)
    curves=[]
    for a in field:
        a=(a-a.mean())/a.std()
        numerator=(fftconvolve(a*a,ones,mode='full')+fftconvolve(ones,(a*a)[::-1,::-1],mode='full')
            -2*fftconvolve(a,a[::-1,::-1],mode='full'))
        sums=np.histogram(h[mask],EDGES,weights=np.maximum(numerator[mask],0))[0]
        curves.append(sums/count)
    return np.mean(curves,axis=0),count,weights


def common_indices(results):
    """Match exact source coordinates, with successful tracks in every setting."""
    shared=set(map(tuple,results[0].xy))
    for r in results[1:]:shared.intersection_update(map(tuple,r.xy))
    locations=sorted(shared)
    return [np.array([{tuple(x):i for i,x in enumerate(r.xy)}[x] for x in locations],int) for r in results]


def configure(archive, members=6, *, cases_config, generator_source):
    ensure_writable(archive)
    selection=json.loads((archive/'selection.json').read_text())
    base=json.loads((ROOT/'configs/experiments/config_synthetic_event.json').read_text())['models'][0]
    base['generator']['output_timesteps']=2
    cases_config=Path(cases_config).resolve(); generator_source=Path(generator_source).resolve()
    domain=json.loads(cases_config.read_text())
    source=selection['rain_parameters']
    config=dict(schema_version=1,members=members,seed=20261123,
        generator_source=str(generator_source),generator_sha256=sha256(generator_source.read_bytes()).hexdigest(),
        cases_config_source=str(cases_config), cases_config_sha256=sha256(cases_config.read_bytes()).hexdigest(),
        selection_sha256=sha256((archive/'selection.json').read_bytes()).hexdigest(),
        model=base,domain=domain['domains'][0],cascade=domain['cascades'][0],rain_parameters=source,
        motion=selection['motion'],motion_spectral_exponent=2.562662,
        motion_exponent_basis='Exploratory observed accepted shared 30-100km zeta2+2; prescribed single spectral power law at all resolved frequencies, no imposed30km break.',
        tracking_parameters=selection['lk_parameters'],tracking_settings=[dict(window=w,max_level=l) for w,l in SETTINGS],
        conditions=['transport_only','evolving'],
        design='Six independent one-pair members after24step AR burn-in; same initial parent rain and motion across conditions; same images across tracking settings. Common-successful-track and each-setting populations; common accepted subset retained as sensitivity.',
        no_database_writes=True)
    atomic_json(archive/'experiment.json',config)
    atomic_json(ROOT/'configs/experiments/lk_window_attribution_v1.json',config)
    shutil.copy2(generator_source,archive/'stochastic_event_frozen.py')
    return config


def member_data(g, config, member):
    model=g.parse_event_model(config['model'],config['domain'],config['cascade'])
    params=g.prepare_rain_parameters(config['rain_parameters'],model)
    seeds=np.random.SeedSequence([config['seed'],member]).generate_state(3).tolist()
    rain_rng=np.random.default_rng(seeds[0]);motion_rng=np.random.default_rng(seeds[1])
    motion=config['motion'];mu=motion['mean_velocity_m_s'];sd=motion['stdev_velocity_m_s']
    adv=g.AdvectionParameters(mu[0],sd[0],mu[1],sd[1],config['motion_spectral_exponent'],{'experiment':'BOM window attribution'})
    u,v=g.generate_latent_advection(model,adv,motion_rng);flow=np.stack([u,v])*.3
    band=g.filter_gaussian((model.parent_rows,model.parent_cols),model.cascade_levels)
    history=[];current=None
    for _ in range(model.ar_order):
        current=g._new_rain_field(model,params,rain_rng)
        history.insert(0,g.decomposition_fft(current,band,compute_stats=True,normalize=True))
    for _ in range(model.burn_in_timesteps):
        current,nxt=g._advance_rain(model,params,history,flow,band,rain_rng)
        history=[nxt]+history[:model.ar_order-1]
    evolve,_=g._advance_rain(model,params,history,flow,band,rain_rng)
    transport,backward=g.extrapolation.get_method('semilagrangian')(current,flow,1,outval=-.1,return_displacement=True)
    crop=(model.row_slice,model.column_slice)
    before=current[crop].copy();after=np.stack([transport[0][crop],evolve[crop]])
    yy,xx=np.indices(before.shape);local=np.column_stack([xx.ravel(),yy.ravel()]).astype(float)
    offset=np.array([model.column_slice.start,model.row_slice.start])
    displacement,residual=forward_displacement(backward,local+offset)
    if residual.max()>1e-4:raise ValueError(f'Transport inversion failed: {residual.max()}')
    truth=displacement.T.reshape(2,*before.shape)/.3
    return dict(before_dbr=before.astype('f4'),after_dbr=after.astype('f4'),
        prescribed_velocity=np.stack([u[crop],v[crop]]).astype('f4'),interval_velocity=truth.astype('f4'),
        seeds=np.array(seeds),max_inverse_residual_pixels=np.array(residual.max()),
        resolved_parameters_json=np.array(json.dumps(clean(params.to_dict()),default=str)))


def run(archive):
    ensure_writable(archive)
    config=json.loads((archive/'experiment.json').read_text())
    if sha256((archive/'selection.json').read_bytes()).hexdigest()!=config['selection_sha256']:raise ValueError('Selection changed')
    g=load_generator(archive/'stochastic_event_frozen.py',config['generator_sha256'])
    # Snapshot every directly involved local module, including core tracking and generation.
    sources=[Path(__file__),Path(g.__file__)]
    import inspect
    from pysteps_param import gen_calibrated_stoch_field
    from pysteps.tracking.lucaskanade import track_features
    from pysteps_param.advection import _sparse_lk
    sources += [Path(inspect.getsourcefile(f)) for f in [gen_calibrated_stoch_field,track_features,_sparse_lk]]
    hashes={str(p):sha256(p.read_bytes()).hexdigest() for p in sources}
    identity=digest(dict(config=config,sources=hashes,packages={p:metadata.version(p) for p in ['numpy','scipy','pysteps','pysteps-param','opencv-python']}))
    manifest=archive/'execution.json'
    if manifest.exists() and json.loads(manifest.read_text())['identity']!=identity:raise ValueError('Execution sources changed; new archive required')
    atomic_json(manifest,dict(identity=identity,sources=hashes,config_sha256=digest(config)))
    all_metrics=[];curves=[];weights=[];labels=[]
    for member in range(config['members']):
        file=archive/f'member_{member:02d}.npz'
        if not file.exists():
            values=member_data(g,config,member)
            temp=file.with_suffix('.tmp')
            with temp.open('wb') as h:np.savez_compressed(h,**values)
            temp.replace(file)
        with np.load(file,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        record=archive/f'member_{member:02d}.sha256'
        checksum=sha256(file.read_bytes()).hexdigest()
        if record.exists() and record.read_text().strip()!=checksum:raise ValueError('Member checksum changed')
        record.write_text(checksum+'\n')
        for kind,key in [('dense_prescribed','prescribed_velocity'),('dense_interval','interval_velocity')]:
            curve,_,w=dense_structure(data[key]);curves.append(curve);weights.append(w);labels.append([member,'both',0,0,kind])
        outputs={}
        for c,condition in enumerate(config['conditions']):
            results=[]
            for setting in config['tracking_settings']:
                params=deepcopy(config['tracking_parameters']);w=setting['window'];level=setting['max_level']
                params['lk_kwargs'].update(winsize=(w,w),nr_levels=level)
                result=extract_sparse_vectors(np.stack([data['before_dbr'],data['after_dbr'][c]]),parameters=params)
                results.append(result)
            if any(not np.array_equal(results[0].detected_xy,r.detected_xy) for r in results):raise ValueError('Unpaired feature detections')
            common=common_indices(results)
            common_accepted=np.ones(len(common[0]),bool)
            for r,ix in zip(results,common):common_accepted &= ~r.outlier_mask[ix]
            for setting,r,ix in zip(config['tracking_settings'],results,common):
                w=setting['window'];level=setting['max_level'];tag=f'{condition}_w{w}_l{level}'
                outputs.update({tag+'_xy':r.xy,tag+'_uv':r.uv,tag+'_outlier':r.outlier_mask,tag+'_detected':r.detected_xy})
                for pop,index in [('tracked',np.arange(len(r.xy))),('accepted',np.flatnonzero(~r.outlier_mask)),('common',ix),('common_accepted',ix[common_accepted])]:
                    xy=r.xy[index];obs=r.uv[index]/.3
                    truth=sample(data['interval_velocity'],xy);prescribed=sample(data['prescribed_velocity'],xy)
                    for kind,values in [('lk_'+pop,obs),('interval_'+pop,truth),('prescribed_'+pop,prescribed)]:
                        curve,_,wt=structure(xy,values);curves.append(curve);weights.append(wt);labels.append([member,condition,w,level,kind])
                    all_metrics.append(dict(member=member,condition=condition,window=w,max_level=level,population=pop,
                        n=len(xy),detected=len(r.detected_xy),rmse_m_s=float(np.sqrt(np.mean((obs-truth)**2))) if len(xy) else None,
                        bias_m_s=np.mean(obs-truth,axis=0).tolist() if len(xy) else None))
        np.savez_compressed(archive/f'tracks_{member:02d}.npz',**outputs)
        print(f'Paired synthetic member {member+1}/{config["members"]} complete',flush=True)
    np.savez_compressed(archive/'structure_functions.npz',curves=np.array(curves),weights=np.array(weights),labels=np.array(labels,dtype=str))
    atomic_json(archive/'tracking_metrics.json',clean(all_metrics))
    analyse(archive,config,np.array(curves),np.array(weights),np.array(labels,dtype=str),all_metrics)


def analyse(archive,config,curves,weights,labels,metrics):
    ensure_writable(archive)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    summary={};fig,axes=plt.subplots(2,2,figsize=(7.1,5.7),sharex=True,sharey='row',layout='constrained')
    styles={15:':',31:'-',61:'--'}
    for ci,cond in enumerate(config['conditions']):
        ax=axes[0,ci];lower=axes[1,ci]
        for w,level in SETTINGS:
            entry={}
            for kind in ['lk_common','interval_common','prescribed_common','lk_accepted','lk_tracked']:
                mask=(labels[:,1]==cond)&(labels[:,2]==str(w))&(labels[:,3]==str(level))&(labels[:,4]==kind)
                c=curves[mask];wt=weights[mask];mean=np.nanmean(c,axis=0);quad=np.mean(wt,axis=0)
                matrix=distance_matrix(quad)
                entry[kind]=dict(mean_s2=mean.tolist(),fits={f'{lo}-{hi}':fit_power(mean,matrix,(lo,hi)) for lo,hi in [(5,30),(30,100)]})
                if level==2 and kind=='lk_common':
                    h=(EDGES[:-1]+EDGES[1:])/2
                    ax.loglog(h,mean,styles[w],color='black',label=f'{w} pixels')
                    ratio=mean/np.nanmean(curves[(labels[:,1]==cond)&(labels[:,2]==str(w))&(labels[:,3]==str(level))&(labels[:,4]=='interval_common')],axis=0)
                    lower.semilogx(h,ratio,styles[w],color='black')
            summary[f'{cond}_w{w}_l{level}']=entry
        # Common locations coincide across settings; one line represents all truth samples.
        mask=(labels[:,1]==cond)&(labels[:,2]=='31')&(labels[:,3]=='2')&(labels[:,4]=='interval_common')
        ax.loglog(h,np.nanmean(curves[mask],axis=0),color='.55',linewidth=2,label='Sampled transport truth')
        mask=labels[:,4]=='dense_interval';ax.loglog(h,np.nanmean(curves[mask],axis=0),color='.55',ls='-.',label='Full-grid transport truth')
        ax.set_title(['Transport only','With rainfall evolution'][ci]);ax.set_xlim(5,100);lower.set_ylim(0,2.5)
        lower.axhline(1,color='.6',lw=.6);lower.set_xlabel('Separation (km)')
        ax.grid(alpha=.15);lower.grid(alpha=.15)
    axes[0,0].set_ylabel('Standardised $S_2(h)$');axes[1,0].set_ylabel('LK / sampled-truth $S_2$')
    axes[0,0].legend(frameon=False,fontsize=7)
    for suffix in ['pdf','png']:fig.savefig(ROOT/f'figs/lk_synthetic_window_attribution.{suffix}',dpi=400)
    plt.close(fig)
    atomic_json(archive/'summary.json',clean(summary))
    atomic_json(ROOT/'figs/lk_synthetic_window_attribution_provenance.json',dict(archive=str(archive),execution=json.loads((archive/'execution.json').read_text()),member_checksums={p.name:p.read_text().strip() for p in archive.glob('member_*.sha256')}))
    (ROOT/'figs/lk_synthetic_window_attribution_caption.txt').write_text(
        'Paired synthetic Lucas–Kanade window attribution pilot. Six independently seeded, static single-power-law Gaussian motion fields (2D spectral exponent 2.562662) transport calibrated synthetic rainfall on a 1000 km parent grid; statistics use the central 250×250 km, 1 km grid. Rainfall parameters come from a representative 29 April 2025 Sydney field in an upper-tercile storm. Left: pure transport; right: one AR2 rainfall-evolution step after a 24-step burn-in, starting from exactly the same rain and motion as the left condition. Black curves use 15,31,61 pixel tracking windows at common maximum pyramid level2 (levels0–2). Other LK settings are fixed, including1000 corners. Each curve is the equal-member, equal-component mean of separately standardised U and V squared increments, at source locations successfully tracked by every setting including the operational31-pixel/level3 control. The grey solid curve uses finite-interval transport truth at those same locations; grey dash-dot uses all grid-point pairs. The bottom row divides LK by sampled truth. Only bins with at least30 pairs and fields with at least20 vectors contribute. Truth is the inverted numerical transport map, not simply local prescribed velocity times timestep. The motion spectrum has no imposed30km break, but finite-grid/crop effects remain; rainfall retains its15km spectral break. Six members give a qualitative pilot, not a calibrated rejection test or a parameter optimisation. The operational level3 control, each-setting track populations, accepted-only results, motion-source truth and per-member fields are archived separately. Rainfall evolution contributes to apparent motion and is not automatically LK error.\n')
    print('Synthetic attribution figure and summary written',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--configure',action='store_true');p.add_argument('--members',type=int,default=6)
    p.add_argument('--cases-config',type=Path,help='Authoritative cases database/domain configuration (configuration only)')
    p.add_argument('--generator-source',type=Path,help='Explicit stochastic_event source to freeze (configuration only)')
    args=p.parse_args()
    if args.configure:
        if args.cases_config is None or args.generator_source is None:p.error('--configure requires --cases-config and --generator-source')
        if (args.archive/'experiment.json').exists():raise ValueError('Configuration already exists')
        if args.members<2:raise ValueError('At least two independent members required')
        configure(args.archive,args.members,cases_config=args.cases_config,generator_source=args.generator_source)
    run(args.archive)

if __name__=='__main__':main()
