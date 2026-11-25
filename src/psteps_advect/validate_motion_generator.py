"""Independent finite-grid validation of the existing Gaussian motion generator.

Calls the frozen generator at 250x250 directly. No rainfall, LK, cropping,
quantile mapping or parameter tuning is involved. Realisations, not pixels,
are independent Monte Carlo replicates.
"""
from .provenance import ensure_writable
from copy import deepcopy
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import argparse
import inspect
import json
import shutil
import numpy as np
from scipy.signal import fftconvolve
from .cases_io import atomic_json
from .lk_variograms import clean
from .lk_inverse import fit_curve, BINS
from .spatial_structure import EDGES
from .synthetic_lk import ROOT, load_generator

ARCHIVE=Path.home()/'data/alan/psteps_advect_data/runs/paper/motion_generator/direct250_v1'
SOURCE=Path.home()/'data/alan/psteps_advect_data/runs/lk_inverse/q2_chi30_v1/stochastic_event_frozen.py'


def geometry(n):
    """Full FFT lattice and nonperiodic grid-pair geometry, in 1-km pixels."""
    fy,fx=np.meshgrid(np.fft.fftfreq(n),np.fft.fftfreq(n),indexing='ij')
    radius=np.hypot(fx,fy)
    ly,lx=np.meshgrid(np.arange(-n+1,n),np.arange(-n+1,n),indexing='ij')
    lag=np.hypot(lx,ly);pairs=(n-np.abs(lx))*(n-np.abs(ly))
    positive=lag>0;count=np.histogram(lag[positive],EDGES,weights=pairs[positive])[0]
    spectral_edges=np.geomspace(1/n,.5,25)
    # One representative of each conjugate pair. Exclude real Nyquist/DC modes.
    modes=(fx>0)&(fx<.5)&(radius<=.5)
    bins=np.minimum(np.searchsorted(spectral_edges,radius[modes],side='right')-1,len(spectral_edges)-2)
    spectral_count=np.bincount(bins,minlength=len(spectral_edges)-1)
    log_frequency=np.divide(np.bincount(bins,weights=np.log(radius[modes]),minlength=len(spectral_count)),
        spectral_count,out=np.full(len(spectral_count),np.nan),where=spectral_count>0)
    return dict(n=n,radius=radius,positive=positive,lag=lag,pairs=pairs,count=count,
        ly=ly,lx=lx,modes=modes,spectral_bins=bins,spectral_count=spectral_count,log_frequency=log_frequency)


def periodic_s2(power,g):
    """Exact circular covariance; average with the ordinary estimator's lag weights."""
    n=g['n'];cov=np.fft.ifft2(power).real/n**2
    # power is |FFT(z)|^2; ifft(power)/N = circular mean product.
    gamma2=2*(cov[0,0]-cov)
    values=gamma2[g['ly']%n,g['lx']%n]
    p=g['positive']
    numerator=np.histogram(g['lag'][p],EDGES,weights=(values*g['pairs'])[p])[0]
    return np.divide(numerator,g['count'],out=np.full(g['count'].shape,np.nan),where=g['count']>0)


def ordinary_s2(z,g):
    """All ordinary grid-point pairs, independently of sparse-point diagnostics."""
    ones=np.ones(z.shape)
    numerator=fftconvolve(z*z,ones,mode='full')+fftconvolve(ones,(z*z)[::-1,::-1],mode='full')-2*fftconvolve(z,z[::-1,::-1],mode='full')
    positive=g['positive']
    sums=np.histogram(g['lag'][positive],EDGES,weights=numerator[positive])[0]
    return np.divide(sums,g['count'],out=np.full(g['count'].shape,np.nan),where=g['count']>0)


def spectrum_statistics(z,g):
    power=np.abs(np.fft.fft2(z))**2
    logs=np.log(power[g['modes']]/z.size**2)
    b=g['spectral_bins'];counts=g['spectral_count']
    spectrum=np.divide(np.bincount(b,weights=logs,minlength=len(counts)),counts,
        out=np.full(len(counts),np.nan),where=counts>0)
    x=g['log_frequency'];use=(np.exp(x)>=1/125)&(np.exp(x)<=1/4)&np.isfinite(spectrum)
    # Mean log periodogram avoids count-dependent log(arithmetic-mean) bias.
    beta=-np.polyfit(x[use],spectrum[use],1)[0]
    return power,spectrum,float(beta)


def clone_rng(seed):
    """Replay a seed or a supplied Generator without advancing the caller."""
    if isinstance(seed,np.random.Generator):
        result=np.random.default_rng();result.bit_generator.state=deepcopy(seed.bit_generator.state)
        return result
    return np.random.default_rng(seed)


def validate_one(generator,beta,mean,sd,rng_seed,g):
    rng=clone_rng(rng_seed)
    white=rng.standard_normal((g['n'],g['n']))
    y=generator((g['n'],g['n']),beta,mean,sd,clone_rng(rng_seed))
    # A second output with the same white noise checks affine normalisation.
    z=generator((g['n'],g['n']),beta,0.,1.,clone_rng(rng_seed))
    error_affine=float(np.max(abs(y-(mean+sd*z))))
    # Predict every Fourier coefficient using Parseval to resolve the scalar
    # gain, without reproducing the generator's inverse-FFT normalisation.
    r=g['radius'];amplitude=np.zeros_like(r);nonzero=r>0;amplitude[nonzero]=r[nonzero]**(-beta/2)
    predicted=np.fft.fft2(white)*amplitude
    raw_sd=np.sqrt(np.sum(abs(predicted)**2))/y.size
    predicted*=sd/raw_sd
    measured=np.fft.fft2(y-y.mean())
    transfer_error=float(np.linalg.norm(measured-predicted)/np.linalg.norm(predicted))
    power,log_power,estimated_beta=spectrum_statistics(z,g)
    circular=periodic_s2(power,g)
    ordinary=ordinary_s2(z,g)
    # Circular gamma is exactly the spatial mean squared increment at a shift.
    shifts=[(0,1),(3,4),(0,25),(30,40)]
    covariance=np.fft.ifft2(power).real/y.size
    circular_identity_error=max(abs(float(np.mean((z-np.roll(z,(dy,dx),axis=(0,1)))**2))-
        2*(covariance[0,0]-covariance[dy,dx])) for dy,dx in shifts)
    return dict(mean_error=abs(float(y.mean())-mean),sd_error=abs(float(y.std())-sd),
        affine_error=error_affine,transfer_relative_error=transfer_error,circular_identity_error=float(circular_identity_error),
        estimated_beta=estimated_beta,ordinary=ordinary,periodic=circular,log_power=log_power),y


def make_config():
    return dict(schema_version=1,shape=[250,250],pixel_size_km=1.,master_seed=2026112302,
        calibration_betas=np.round(np.arange(2.2,3.401,.2),4).tolist(),validation_betas=[2.3,2.7,3.1],
        calibration_members=128,validation_members=128,components=['U','V'],means=[4.219145419209336,3.416157982124929],
        standard_deviations=[2.1478831533455245,2.0503448319911017],
        spectral_fit_wavelength_km=[4,125],variogram_fit_separation_km=[5,100],
        thresholds=dict(moment_absolute=1e-10,affine_absolute=1e-10,transfer_relative=1e-10,
            circular_identity_absolute=1e-10,ensemble_spectral_beta_error=.03,ensemble_inverse_beta_error=.1),
        source=str(SOURCE),source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        design='Direct250km periodic FFT generation; no crop/rainfall/LK. Equal U/V and member weights. Paired phase streams across beta; disjoint calibration/validation namespaces. Existing frozen Gaussian+affine generator.',
        packages={p:version(p) for p in ['numpy','scipy','pysteps','pysteps-param']})


def run(out):
    ensure_writable(out)
    if (out/'results.npz').exists():raise ValueError('Completed numerical archive exists; use --analyse-only')
    out.mkdir(parents=True,exist_ok=False)
    config=make_config();atomic_json(out/'experiment.json',config)
    shutil.copy2(SOURCE,out/'stochastic_event_frozen.py');shutil.copy2(__file__,out/'validation_source.py')
    atomic_json(out/'execution.json',dict(validator_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        generator_sha256=config['source_sha256']))
    gen=load_generator(out/'stochastic_event_frozen.py',config['source_sha256']).generate_power_law_gaussian_field
    g=geometry(250);rows=[];ordinary=[];periodic=[];spectra=[];metrics=[]
    for stage,betas,n in [('calibration',config['calibration_betas'],config['calibration_members']),
                          ('validation',config['validation_betas'],config['validation_members'])]:
        for beta in betas:
            for member in range(n):
                # Match the earlier motion seed namespace, but draw the target
                # lattice directly. Cross-domain fields are not paired crops.
                motion_seed=int(np.random.SeedSequence([config['master_seed'],0 if stage=='calibration' else 1,member]).generate_state(2)[1])
                motion_rng=np.random.default_rng(motion_seed)
                # Generator normally consumes one stream sequentially for U/V.
                # Record its state before each component so we can replay it.
                for c in range(2):
                    state=motion_rng.bit_generator.state
                    seed_rng=np.random.default_rng();seed_rng.bit_generator.state=state
                    # validate_one accepts a copied generator to preserve exact
                    # sequential U/V white-noise stream semantics.
                    stat,y=validate_one(gen,beta,config['means'][c],config['standard_deviations'][c],seed_rng,g)
                    motion_rng.standard_normal((250,250))
                    rows.append([stage,str(beta),str(member),str(c)])
                    ordinary.append(stat.pop('ordinary'));periodic.append(stat.pop('periodic'));spectra.append(stat.pop('log_power'))
                    metrics.append([stat[k] for k in METRICS])
                    if member==0 and stage=='calibration' and beta in [2.2,2.8,3.4]:
                        np.save(out/f'example_b{beta:.1f}_{config["components"][c]}.npy',y)
            atomic_json(out/'status.json',dict(status='running',last_stage=stage,last_beta=beta,fields=len(rows)))
            print(f'{stage} beta={beta:.1f}: {n} independent U/V pairs complete',flush=True)
    np.savez_compressed(out/'results.npz',labels=np.array(rows),ordinary=np.array(ordinary),periodic=np.array(periodic),
        log_spectrum=np.array(spectra),metrics=np.array(metrics),log_frequency=g['log_frequency'])
    atomic_json(out/'numerical_cache.json',dict(sha256=sha256((out/'results.npz').read_bytes()).hexdigest(),fields=len(rows)))
    analyse(out)


METRICS=['mean_error','sd_error','affine_error','transfer_relative_error','circular_identity_error','estimated_beta']


def analyse(out):
    ensure_writable(out)
    config=json.loads((out/'experiment.json').read_text());expected=json.loads((out/'numerical_cache.json').read_text())
    assert sha256((out/'results.npz').read_bytes()).hexdigest()==expected['sha256']
    with np.load(out/'results.npz',allow_pickle=False) as z:data={k:z[k] for k in z.files}
    labels=data['labels'];metrics=data['metrics'];beta_grid=config['calibration_betas'];results=[]
    def pairs(kind,stage,beta):
        mask=(labels[:,0]==stage)&(labels[:,1]==str(beta))
        selected=data[kind][mask]
        return selected.reshape(-1,2,selected.shape[-1]).mean(1)
    # Inverse recovery uses nonperiodic all-pair S2, as in the preceding study.
    for ncal,nval,label in [(6,4,'small_ensemble'),(128,128,'large_ensemble')]:
        forward=np.array([pairs('ordinary','calibration',b)[:ncal].mean(0) for b in beta_grid])
        cases=[]
        for beta in config['validation_betas']:
            target=pairs('ordinary','validation',beta)[:nval].mean(0)
            fit=fit_curve(beta_grid,forward,target)
            cases.append(dict(beta=beta,recovered=fit['beta'],error=fit['beta']-beta,log_rmse=fit['log_rmse'],boundary=fit['boundary']))
        results.append(dict(design=label,calibration_members=ncal,validation_members=nval,cases=cases,
            mae=float(np.mean([abs(r['error']) for r in cases]))))
    spectral=[]
    for stage,betas in [('calibration',beta_grid),('validation',config['validation_betas'])]:
        for beta in betas:
            m=(labels[:,0]==stage)&(labels[:,1]==str(beta));est=metrics[m,-1].reshape(-1,2).mean(1)
            spectral.append(dict(stage=stage,beta=beta,mean=float(est.mean()),bias=float(est.mean()-beta),
                between_pair_quantiles=np.quantile(est,[.025,.5,.975]),monte_carlo_se=float(est.std(ddof=1)/np.sqrt(len(est)))))
    maxima={k:float(metrics[:,i].max()) for i,k in enumerate(METRICS[:-1])};threshold=config['thresholds']
    checks=dict(moments=max(maxima['mean_error'],maxima['sd_error'])<=threshold['moment_absolute'],
        affine=maxima['affine_error']<=threshold['affine_absolute'],
        spectral_transfer=maxima['transfer_relative_error']<=threshold['transfer_relative'],
        circular_covariance_identity=maxima['circular_identity_error']<=threshold['circular_identity_absolute'],
        ensemble_spectral_slopes=max(abs(r['bias']) for r in spectral)<=threshold['ensemble_spectral_beta_error'],
        ensemble_inverse_recovery=max(abs(r['error']) for r in results[1]['cases'])<=threshold['ensemble_inverse_beta_error'])
    # Variogram slope is descriptive; nominal beta-2 is not a finite-grid test.
    summary=dict(config=config,fields=len(labels),generated_pairs=len(labels)//2,
        independent_phase_pairs=config['calibration_members']+config['validation_members'],
        numerical_maxima=maxima,spectral_estimates=spectral,inverse_recovery=results,checks=checks,
        conclusion='passed' if all(checks.values()) else 'some_checks_failed',
        warning='Finite periodic domain and per-realisation variance normalisation define the model. beta-2 is not an exact finite-grid variogram prediction. U/V histograms are not forced to Normal sample quantiles.')
    atomic_json(out/'summary.json',clean(summary));atomic_json(out/'status.json',dict(status='complete',validation=summary['conclusion'],fields=len(labels)))
    make_figures(out,data,summary,pairs)
    print(json.dumps(clean(dict(checks=checks,maxima=maxima,recovery=results)),indent=2),flush=True)


def make_figures(out,data,summary,pairs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    chosen=[2.2,2.8,3.4];h=(EDGES[:-1]+EDGES[1:])/2;freq=np.exp(data['log_frequency']);use=np.isfinite(freq)
    fig,axes=plt.subplots(2,3,figsize=(7.1,5.1),layout='constrained')
    for c,beta in enumerate(chosen):
        logp=pairs('log_spectrum','calibration',beta);mean=logp.mean(0);lo,hi=np.quantile(logp,[.025,.975],axis=0)
        ax=axes[0,c];ax.fill_between(freq[use],np.exp(lo[use]),np.exp(hi[use]),color='.85')
        ax.loglog(freq[use],np.exp(mean[use]),color='black',label='Generated')
        fit=(freq>=1/125)&(freq<=1/4)&use;offset=np.mean(mean[fit]+beta*np.log(freq[fit]))
        ax.loglog(freq[use],np.exp(offset)*freq[use]**(-beta),color='.4',ls='--',label='Prescribed slope')
        ax.set_title(r'$\beta=$'+f'{beta:.1f}');ax.set_xlabel(r'Wavenumber (km$^{-1}$)');ax.grid(alpha=.15)
        a=pairs('ordinary','calibration',beta);b=pairs('periodic','calibration',beta);q=np.quantile(a,[.025,.975],axis=0)
        ax=axes[1,c];ax.fill_between(h[BINS],q[0,BINS],q[1,BINS],color='.85')
        ax.loglog(h[BINS],a.mean(0)[BINS],color='black',label='Ordinary pairs')
        ax.loglog(h[BINS],b.mean(0)[BINS],color='.4',ls='--',label='Periodic covariance')
        ax.set_xlabel('Separation (km)');ax.grid(alpha=.15)
    axes[0,0].set_ylabel('Geometric-mean mode power');axes[1,0].set_ylabel('Standardised $S_2(h)$')
    axes[0,0].legend(frameon=False,fontsize=6);axes[1,0].legend(frameon=False,fontsize=6)
    save_figure(fig,'motion_generator_250_structure',out)
    fig,axes=plt.subplots(1,2,figsize=(7.1,3),layout='constrained')
    for stage,style,marker in [('calibration','-','o'),('validation','--','s')]:
        r=[r for r in summary['spectral_estimates'] if r['stage']==stage]
        axes[0].errorbar([a['beta'] for a in r],[a['mean'] for a in r],
            yerr=[1.96*a['monte_carlo_se'] for a in r],ls=style,marker=marker,color='black',ms=3,label=stage.capitalize())
    axes[0].plot([2.2,3.4],[2.2,3.4],color='.6',ls=':');axes[0].set_xlabel(r'Prescribed $\beta$');axes[0].set_ylabel(r'Spectral estimate of $\beta$')
    for result,style,marker in zip(summary['inverse_recovery'],['--','-'],['s','o']):
        rows=result['cases'];axes[1].plot([r['beta'] for r in rows],[r['recovered'] for r in rows],ls=style,marker=marker,color='black',ms=4,
            label=f'{result["calibration_members"]} / {result["validation_members"]} members')
    axes[1].plot([2.2,3.4],[2.2,3.4],color='.6',ls=':');axes[1].set_xlabel(r'Prescribed $\beta$');axes[1].set_ylabel(r'$S_2$ inverse estimate of $\beta$')
    for ax in axes:ax.grid(alpha=.15);ax.legend(frameon=False,fontsize=7)
    save_figure(fig,'motion_generator_250_recovery',out)
    plt.close('all')


def save_figure(fig,name,out):
    for ext in ['pdf','png']:fig.savefig(ROOT/f'figs/{name}.{ext}',dpi=400)
    atomic_json(ROOT/f'figs/{name}_provenance.json',dict(archive=str(out),
        source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        summary_sha256=sha256((out/'summary.json').read_bytes()).hexdigest()))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE);p.add_argument('--analyse-only',action='store_true')
    args=p.parse_args();analyse(args.archive) if args.analyse_only else run(args.archive)

if __name__=='__main__':main()
