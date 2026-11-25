"""Model-independent q=2 scaling diagnostics from cached sparse LK variograms."""
from .provenance import ensure_writable
import argparse
import hashlib
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.optimize import minimize_scalar

from .cases_io import atomic_json
from .lk_variograms import clean, storm_totals
from .spatial_structure import EDGES, FINE_MID, FINE_BIN, ratio_curves

WINDOWS=((5,30),(10,30),(15,40),(20,50),(30,100),(40,100),(40,125),(5,100))
SOURCE=Path.home()/"data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1"
ROOT=Path.home()/"data/alan/psteps_advect_data/runs/paper/lk_scaling"
FIGS=Path(__file__).resolve().parents[2]/"figs"
SEED=20261127


def distance_matrix(weights):
    """Rows are within-bin separation probabilities under equal-time weighting."""
    weights=np.asarray(weights,float)
    matrix=np.zeros((len(EDGES)-1,len(FINE_MID)))
    matrix[FINE_BIN,np.arange(len(FINE_MID))]=weights
    return ratio_curves(matrix,matrix.sum(1)[:,None])


def power_predictions(amplitude, exponent, matrix):
    """S2 = amplitude * (h/30 km)^exponent, averaged over each observed bin."""
    return amplitude*(matrix@np.power(FINE_MID/30.,exponent))


def fit_power(values, matrix, window):
    """Equal-bin log-residual fit, including actual within-bin separations.

    The two parameters are amplitude at 30 km and exponent. No covariance
    model, additive nugget correction or data-dependent window optimisation
    is involved. Bounds are numerical safeguards, not an inferred physical law.
    """
    values=np.asarray(values,float)
    mask=(EDGES[:-1]>=window[0])&(EDGES[1:]<=window[1])&np.isfinite(values)&(values>0)
    mask &= np.isfinite(matrix).all(axis=1)
    if mask.sum()<4:raise ValueError("At least four supported bins required")
    observed=np.log(values[mask]);design=matrix[mask]
    def evaluate(exponent):
        log_shape=np.log(design@np.power(FINE_MID/30.,exponent))
        log_amplitude=np.mean(observed-log_shape)
        residual=log_amplitude+log_shape-observed
        return float(np.mean(residual**2)),log_amplitude,residual
    optimum=minimize_scalar(lambda z:evaluate(z)[0],bounds=(-1.,3.),method='bounded',options={'xatol':1e-8})
    loss,log_amplitude,residual=evaluate(optimum.x)
    variation=np.sum((observed-observed.mean())**2)
    prediction=power_predictions(np.exp(log_amplitude),optimum.x,matrix)
    # Effective distances are geometric means; used for plotting and finite differences only.
    effective=np.exp(design@np.log(FINE_MID))
    return {'amplitude_at_30km':float(np.exp(log_amplitude)),'exponent':float(optimum.x),
        'log_rmse':float(np.sqrt(loss)),
        'max_relative_departure':float(np.max(abs(np.exp(residual)-1))),
        'r_squared_log':float(1-np.sum(residual**2)/variation) if variation>0 else None,
        'bins':int(mask.sum()),'window_km':list(window),
        'effective_span_decades':float(np.log10(effective.max()/effective.min())),
        'prediction':prediction.tolist(),'boundary':bool(optimum.x < -.99 or optimum.x > 2.99)}


def local_slopes(values, matrix):
    """Adjacent-bin log differences; NaN for unavailable bins, not zero."""
    h=np.exp(matrix@np.log(FINE_MID))
    with np.errstate(invalid='ignore',divide='ignore'):
        slope=np.diff(np.log(values))/np.diff(np.log(h))
    return np.sqrt(h[:-1]*h[1:]),slope


def bootstrap_curves(sums,counts,weights,draws):
    """Preserve equal valid-time ratios separately for U and V, then average."""
    n=len(sums)
    values=2*ratio_curves(draws@sums.reshape(n,-1),draws@counts.reshape(n,-1))
    values=values.reshape(len(draws),2,-1)
    w=(draws@weights.reshape(n,-1)).reshape(len(draws),2,-1)
    # Geometry masses are eligible-field counts, so normalise each component
    # separately before the equal-component average (supports need not match).
    matrices=np.array([[distance_matrix(w[b,c]) for c in range(2)] for b in range(len(draws))])
    return values,matrices


def calculate(source,out,replicates=1000):
    ensure_writable(out)
    out.mkdir(parents=True,exist_ok=False)
    original=json.loads((source/'summary.json').read_text())
    metadata=original['metadata'];n=metadata['storms']
    rng=np.random.default_rng(SEED)
    draws=rng.multinomial(n,np.full(n,1/n),size=replicates).astype(float)
    results={};cache={};main_sums=None;main_counts=None;main_weights=None
    with np.load(source/'field_statistics.npz',allow_pickle=False) as archive:
        index=archive['storm_index'];weights=archive['distance_weights'][:,:,0].transpose(2,0,1,3)
        for kind in ('standardised','raw'):
            # Slice a loaded array once: no source vectors or database reads.
            data=archive[kind][:,:,:,0]
            sums,counts=storm_totals(data,index,n)
            for pop,population in enumerate(('accepted','tracked')):
                values,matrices=bootstrap_curves(sums[:,pop],counts[:,pop],weights[:,pop],np.ones((1,n)))
                values=values[0];matrices=matrices[0]
                key=f'{population}_{kind}'
                results[key]={}
                for c,name in enumerate(('U','V','shared')):
                    y=values[c] if c<2 else values.mean(0)
                    matrix=matrices[c] if c<2 else matrices.mean(0)
                    x,slope=local_slopes(y,matrix)
                    results[key][name]={'s2':y,'effective_distance_km':np.exp(matrix@np.log(FINE_MID)),
                        'local_distance_km':x,'local_slope':slope,
                        'fits':{f'{lo}-{hi}':fit_power(y,matrix,(lo,hi)) for lo,hi in WINDOWS}}
                cache[f'{key}_sums']=sums[:,pop];cache[f'{key}_fields']=counts[:,pop]
                if key=='accepted_standardised':
                    main_sums=sums[:,pop];main_counts=counts[:,pop];main_weights=weights[:,pop]
        cache['distance_weights']=weights;cache['storm_ids']=archive['storm_ids']
        # Fixed full-primary-range cohort has the same times across all plotted lags.
        data=archive['standardised'][:,0,:,0]
        primary=(EDGES[:-1]>=5)&(EDGES[1:]<=100)
        fixed=np.isfinite(data[:,:,primary]).all(axis=(1,2))
        fixed_curve=2*np.nanmean(data[fixed],axis=0)
        fixed_count=int(fixed.sum())
    boot_y,boot_matrix=bootstrap_curves(main_sums,main_counts,main_weights,draws)
    boot_parameters=np.zeros((3,len(WINDOWS),replicates,2))
    for c,name in enumerate(('U','V','shared')):
        y=boot_y[:,c] if c<2 else boot_y.mean(1)
        matrices=boot_matrix[:,c] if c<2 else boot_matrix.mean(1)
        slopes=np.array([local_slopes(v,m)[1] for v,m in zip(y,matrices)])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            ci=np.nanquantile(y,[.025,.975],axis=0)
            slope_ci=np.nanquantile(slopes,[.025,.975],axis=0)
        record=results['accepted_standardised'][name]
        record.update(s2_ci95=ci,local_slope_ci95=slope_ci)
        for j,window in enumerate(WINDOWS):
            samples=[]
            for b,(curve,matrix) in enumerate(zip(y,matrices)):
                fit=fit_power(curve,matrix,window)
                samples.append([fit['amplitude_at_30km'],fit['exponent']])
            samples=np.asarray(samples);boot_parameters[c,j]=samples
            record['fits'][f'{window[0]}-{window[1]}']['parameter_ci95']=np.quantile(samples,[.025,.975],axis=0)
        print(f'{name}: {len(WINDOWS)} intervals x {replicates} whole-storm fits',flush=True)
    # Interval comparisons use paired draws, not independently computed limits.
    contrast=boot_parameters[2,0,:,1]-boot_parameters[2,4,:,1]
    hashes={name:hashlib.sha256((source/name).read_bytes()).hexdigest()
            for name in ('summary.json','metadata.json','field_statistics.npz')}
    result={'source_directory':str(source),'source_sha256':hashes,
        'source_run':metadata['source_run'],'source_manifest_sha256':metadata['source_manifest_sha256'],
        'source_pair_inventory_sha256':metadata['source_pair_inventory_sha256'],
        'storms':n,'seed':SEED,'replicates':replicates,'edges_km':EDGES,
        'windows_km':WINDOWS,'normalisation':metadata['normalisation'],
        'weighting':'equal eligible valid-time within each bin; equal U/V weight for shared curves',
        'fit_objective':'equal lag-bin log-residual weights; bin-averaged power law; no Matérn or nugget correction',
        'exponent_numerical_bounds':[-1,3],'shared_short_minus_long_ci95':np.quantile(contrast,[.025,.975]),
        'fixed_primary_cohort':{'fields':fixed_count,'s2':fixed_curve},'results':results,
        'software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    np.savez_compressed(out/'storm_summaries.npz',**cache)
    np.savez_compressed(out/'bootstrap_parameters.npz',parameters=boot_parameters,
        components=np.array(['U','V','shared']),windows_km=np.array(WINDOWS))
    (out/'software_snapshot.py').write_bytes(Path(__file__).read_bytes())
    atomic_json(out/'summary.json',clean(result))
    return clean(result)


def render(summary,figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
        'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
    figdir.mkdir(parents=True,exist_ok=True)
    records=summary['results']['accepted_standardised'];shared=records['shared']
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained')
    for ax in axes:ax.set_xscale('log');ax.set_xlim(5,125);ax.set_xlabel('Separation (km)')
    for c,name in enumerate(('U','V','shared')):
        r=records[name];color='.5' if c<2 else 'k';style=('-','--','-')[c]
        x=np.array(r['effective_distance_km'],float);y=np.array(r['s2'],float)
        axes[0].plot(x,y,color=color,ls=style,lw=.9 if c<2 else 1.3,label=name.capitalize())
        axes[1].plot(r['local_distance_km'],r['local_slope'],color=color,ls=style,lw=.9 if c<2 else 1.3)
    x=np.array(shared['effective_distance_km'],float)
    axes[0].fill_between(x,*np.array(shared['s2_ci95'],float),color='.85',linewidth=0)
    axes[1].fill_between(np.array(shared['local_distance_km'],float),*np.array(shared['local_slope_ci95'],float),color='.85',linewidth=0)
    for window,style in (((5,30),':'),((30,100),'--')):
        fit=shared['fits'][f'{window[0]}-{window[1]}'];lo,hi=window
        # Lines use the continuous power law; point-fit residuals use bin averages.
        h=np.geomspace(lo,hi,101)
        axes[0].plot(h,fit['amplitude_at_30km']*(h/30)**fit['exponent'],'k',ls=style,lw=1,
                     label=f'{lo}–{hi} km fit')
        axes[1].plot([lo,hi],[fit['exponent']]*2,'k',ls=style,lw=1)
    axes[0].set_yscale('log');axes[0].set_ylabel(r'$S_2(h)$')
    axes[1].set_ylabel('Effective increment exponent');axes[1].set_ylim(0,2)
    for c,ax in enumerate(axes):
        ax.text(.03,.96,f'({chr(97+c)})',va='top',transform=ax.transAxes)
        ax.set_xticks([5,10,20,50,100],labels=['5','10','20','50','100'])
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside upper center',ncol=5,frameon=False,fontsize=7.5)
    for ext in ('pdf','png'):fig.savefig(figdir/f'lk_q2_scaling.{ext}',dpi=400)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.1,3.0),layout='constrained')
    positions=np.arange(len(WINDOWS))
    for name,color,offset in (('U','.4',-.15),('V','.65',.15),('shared','k',0)):
        fits=[records[name]['fits'][f'{lo}-{hi}'] for lo,hi in WINDOWS]
        y=np.array([f['exponent'] for f in fits]);ci=np.array([f['parameter_ci95'] for f in fits])[:,:,1]
        ax.errorbar(positions+offset,y,yerr=np.array([y-ci[:,0],ci[:,1]-y]),fmt='o',color=color,
                    ms=3,capsize=2,lw=.8,label=name.capitalize())
    ax.set_xticks(positions,labels=[f'{lo}–{hi}' for lo,hi in WINDOWS])
    ax.set(xlabel='Fitting interval (km)',ylabel='Fitted increment exponent')
    ax.legend(frameon=False,ncol=3,loc='upper right')
    for ext in ('pdf','png'):fig.savefig(figdir/f'lk_q2_interval_sensitivity.{ext}',dpi=400)
    plt.close(fig)
    common=(f"Sparse LK apparent rainfall motion from {summary['storms']} Sydney storms in 2025, "
        f"source run {summary['source_run']}. U and V are projected-grid components of apparent "
        "rainfall-pattern motion over five minutes, influenced by growth, decay and tracking error; "
        "they are not wind velocities. Each component is standardised independently within each "
        "time/population using its mean and population standard deviation. S2 is twice the "
        "classical semivariogram. Within each lag bin, eligible valid times have equal weight; "
        "shared curves average U and V equally. At least 20 vectors per time/population and 30 "
        "within-time pairs per bin are required. Unsupported bins are omitted. No grid interpolation, "
        "Matérn fitting or nugget subtraction is used. Shading/error bars are pointwise 95% "
        f"whole-storm bootstrap intervals ({summary['replicates']:,} resamples, seed {summary['seed']}). "
        "They describe sampling uncertainty, not a power-law-null or simultaneous acceptance envelope. "
        "LK feature spacing is at least 5 km and overlapping 31 km base windows can affect spatial "
        "coherence. Feature sampling is conditional on trackable rainfall structure. Finite-field "
        "standardisation and lag-dependent sampling populations affect interpretation.")
    caption=("Second-order structure-function scaling diagnostic. Panel (a) shows empirical U, V and "
        "shared S2 curves on logarithmic axes; dotted and dashed lines are illustrative power laws "
        "fitted over 5–30 and 30–100 km respectively. Fits minimise equal-bin squared log residuals, "
        "averaging power-law predictions over the archived within-bin pair-distance distribution "
        "with 0.5 km quadrature. Displayed continuous lines can therefore differ slightly from "
        "bin-averaged predictions used for residuals. Panel (b) shows adjacent-bin finite differences "
        "of log S2 against log effective separation, placed at the geometric mean of neighbouring "
        "separations. Effective separations are geometric means under the same pair-distance weights. "
        "These finite differences are descriptive local slopes, not an exact point derivative. "
        "Horizontal segments indicate the two fitted exponents. Light-grey shading applies to "
        "the shared estimate only. The intervals are an explicit exploratory sensitivity set; "
        "no interval is selected by maximising straightness. "+common)
    (figdir/'lk_q2_scaling_caption.txt').write_text(caption+'\n')
    caption=("Sensitivity of fitted second-order increment exponents to separation interval. "
        "Points and error bars show U, V and the equal-component shared estimate for eight "
        "explicit exploratory fitting intervals. Fits use bin-averaged power laws and equal-bin "
        "log-residual weights. Intervals overlap and are not independent experiments. Numeric "
        "bounds on exponent are [-1,3]; all fit and bootstrap coefficients are archived. "
        "A high log-space R-squared alone does not establish scale invariance. "+common)
    (figdir/'lk_q2_interval_sensitivity_caption.txt').write_text(caption+'\n')
    atomic_json(figdir/'lk_q2_scaling_provenance.json',{
        'source_sha256':summary['source_sha256'],'analysis_software_sha256':summary['software_sha256'],
        'render_software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'seed':summary['seed'],'replicates':summary['replicates']})


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=SOURCE)
    parser.add_argument('--analysis-id',default='q2_scaling_v1')
    parser.add_argument('--render-only',type=Path)
    parser.add_argument('--fig-dir',type=Path,default=FIGS)
    args=parser.parse_args(argv)
    if Path(args.analysis_id).name!=args.analysis_id or args.analysis_id in ('.','..'):
        parser.error('Use a simple analysis ID')
    summary=json.loads(args.render_only.read_text()) if args.render_only else calculate(args.source,ROOT/args.analysis_id)
    render(summary,args.fig_dir)
    return 0


if __name__=='__main__':raise SystemExit(main())
