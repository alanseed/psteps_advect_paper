"""Greyscale publication figures for sparse LK spatial diagnostics."""
import hashlib
from pathlib import Path
import numpy as np
from .cases_io import atomic_json
from .spatial_structure import EDGES, model_gamma, bin_predictions


def render(out, summary, sampling, figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
        'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
    figdir.mkdir(parents=True,exist_ok=True)
    x=(EDGES[1:]+EDGES[:-1])/2
    curves=summary['curves'];m=summary['metadata']
    common=(f"Apparent rainfall-motion components U and V from the 2025 Sydney radar archive "
        f"({m['storms']} storms; fixed LK run {m['source_run']}). These are apparent rainfall-pattern "
        "motion estimates over five-minute intervals, influenced by displacement, deformation, growth "
        "and decay, together with tracking error; they are not wind velocities. Variograms are "
        "calculated directly at irregular projected LK feature locations, using Euclidean distances "
        "in the native Albers grid. No dense interpolation or declustering is applied. Each component "
        "in the standardised diagnostics is centred and scaled within each valid time and population by its own mean and "
        "population standard deviation (ddof=0). Only populations with at least 20 vectors and "
        "nonconstant components contribute; a bin needs at least 30 pairs per valid time. "
        "Within-time classical semivariance is half the mean squared increment. Eligible valid "
        "times in the archive estimates have equal weight within each lag/direction; longer storms contribute more times, "
        "and the contributing population can change with lag. Features preferentially sample "
        "trackable rainfall structures, rather than the domain uniformly. "
        "The 5 km feature-detection spacing and overlapping LK windows limit short-lag interpretation. "
        "A nugget is not uniquely attributable to tracking error. Finite-domain standardisation "
        "affects sill/range interpretation, and the sill is not constrained to one.")
    bootstrap_text=(f"Light-grey shading gives pointwise 95% intervals from {m['bootstrap_replicates']:,} "
        "whole-storm resamples, recomputing the equal-time ratio. These are neither "
        "Gaussian-null nor simultaneous envelopes. ")
    captions={}
    for kind in ('standardised','raw','directional','support','sampling','sensitivity'):
        fig,axes=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained',sharey=kind!='support')
        for c,(ax,component) in enumerate(zip(axes,('U','V'))):
            ax.text(.03,.96,f'({chr(97+c)}) {component}',transform=ax.transAxes,va='top')
            h=np.linspace(.01,125,501)
            if kind in ('standardised','raw'):
                key='standardised' if kind=='standardised' else 'raw'
                y=np.array(curves[key]['estimate'],float)[0,c,0]
                ci=np.array(curves[key]['ci95'],float)[:,0,c,0]
                ax.fill_between(x,*ci,color='.85',linewidth=0)
                ax.plot(x,y,'ko',ms=3,label='Accepted')
                ax.plot(x,np.array(curves[key]['estimate'],float)[1,c,0],color='.5',ls='--',lw=1,label='Pre-filter')
                if kind=='standardised':
                    for name,color,style,label in (('matern','k','-','Matérn'),('exponential','.3',':','Exponential')):
                        fit=summary['fits'][component][name]
                        if fit['status']=='ok':ax.plot(h,model_gamma(h,fit['parameters']),color=color,ls=style,lw=1,label=label)
                else:
                    fit=summary['fits'][component]['raw_matern']
                    if fit['status']=='ok':ax.plot(h,model_gamma(h,fit['parameters']),'k-',lw=1,label='Matérn')
                ax.set_ylim(bottom=0)
            elif kind=='sensitivity':
                ax.plot(x,np.array(curves['standardised']['estimate'],float)[0,c,0],
                        'k-',lw=1,label='Classical, all eligible')
                ax.plot(x,np.array(curves['robust']['estimate'],float)[0,c,0],
                        color='.4',ls='--',lw=1,label='Robust, all eligible')
                ax.plot(x,np.array(summary['fixed_cohort'][component]['estimate'],float),
                        color='k',ls=':',lw=1,label='Classical, fixed cohort')
                ax.set_ylim(bottom=0)
            elif kind=='directional':
                for d,style in enumerate(('-','--',':','-.')):
                    y=np.array(summary['directional_matched'][component]['estimate'],float)[d]
                    ax.plot(x,y,color=str(d*.18),ls=style,lw=1,label=('Grid x','45°','Grid y','135°')[d])
                ax.set_ylim(bottom=0)
            elif kind=='support':
                fields=np.array(curves['standardised']['fields'],float)[0,c]
                ax.plot(x,fields[0],'k-',label='Omnidirectional')
                for d,style in enumerate(('--',':','-.',(0,(3,1,1,1,1,1)))):
                    ax.plot(x,fields[d+1],color=str(.2+d*.13),ls=style,lw=1,
                            label=('Grid x','45°','Grid y','135°')[d])
                ax.set_ylim(bottom=0,top=float(np.nanmax(fields))*1.16)
            else:
                check=sampling['results'][component]
                ax.plot(x,np.array(check['matched_observed'],float),'ko',ms=3,label='Observed, matched geometry')
                ax.fill_between(x,*np.array(check['interval95'],float),color='.85',linewidth=0)
                ax.plot(x,np.array(check['mean'],float),'k-',lw=1,label='Simulated, standardised')
                fit=summary['fits'][component]['matern']
                ax.plot(h,model_gamma(h,fit['parameters']),color='.4',ls=':',lw=1,label='Input Matérn')
                ax.set_ylim(bottom=0)
            ax.set(xlim=(0,125),xlabel='Separation (km)')
            if c==0:ax.set_ylabel('Contributing valid times' if kind=='support' else
                'Semivariance (m² s⁻²)' if kind=='raw' else 'Standardised semivariance')
        axes[-1].legend(loc='lower right' if kind=='support' else 'upper left',
                        bbox_to_anchor=(.02,.83) if kind!='support' else None,frameon=False,fontsize=7)
        # Place legends in a separate row above the panels to preserve data visibility.
        handles,labels=axes[-1].get_legend_handles_labels()
        axes[-1].get_legend().remove()
        fig.legend(handles,labels,loc='outside upper center',ncol=len(labels),frameon=False,fontsize=8)
        for ext in ('png','pdf'):fig.savefig(figdir/f'lk_variogram_{kind}.{ext}',dpi=400)
        plt.close(fig)
    captions['standardised']=("Standardised apparent-motion semivariograms. Points show accepted tracks; dashed "
        "grey curves show all successful pre-filter tracks. Solid black and dotted grey lines are fitted "
        "Matérn and exponential models. Fits use equal lag-bin weights over 5–100 km; lines below 5 km and beyond 100 km "
        "are extrapolations. Model predictions during fitting average over the observed within-bin "
        "separations using 0.5 km quadrature. No independent-pair likelihood or formal Normality test "
        "is used. The fitted curves describe the standardised observations; they do not identify a "
        "latent transport covariance. "+bootstrap_text+common)
    captions['raw']=("Apparent-motion semivariograms in physical units. Points and shaded intervals show accepted "
        "tracks, the dashed grey curve shows pre-filter tracks, and the solid line is a descriptive "
        "Matérn fit over 5–100 km. Physical component scales are retained; subtraction of the within-time "
        "mean has no effect on pairwise increments. The per-time scaling described below applies "
        "to the accompanying standardised panels, not this physical-unit figure. "+bootstrap_text+common)
    captions['directional']=("Directional standardised apparent-motion semivariograms for accepted tracks. "
        "Directions are measured counterclockwise from projected grid x, modulo 180 degrees, with "
        "angular half-width 22.5 degrees; grid x/y are projected axes. The four directional curves use the same eligible valid times within each lag; the common cohort can change with lag. Original per-direction support and matched support are recorded in the numerical summary. Original directions have their own "
        "lag-dependent contributing population, documented in the support figure. Differences "
        "can still reflect preferential feature geometry within those shared fields. "+common)
    captions['support']=("Spatial support of the accepted-component semivariograms. Curves show the number of "
        "eligible valid times per separation bin for all directions combined and for four individual "
        "directions. Counts are not independent sample sizes. Zero support is not zero semivariance. "+common)
    captions['sensitivity']=("Sensitivity of the accepted-component standardised semivariograms. "
        "The solid line is the primary classical estimate, the dashed grey line is the "
        "Cressie–Hawkins robust estimate using the same eligible bins, and the dotted line "
        "is the classical estimate restricted to valid times with at least 30 pairs in "
        "every omnidirectional bin from 5 to 100 km. Each curve uses equal valid-time "
        "weights within its eligible population. No uncertainty shading is displayed here. "
        "Differences diagnose sensitivity to increment extremes and to lag-dependent "
        "sampling populations; they do not uniquely identify tracking error. "+common)
    captions['sampling']=("Finite-geometry and standardisation diagnostic. Points show the observed "
        "accepted-component estimate averaged equally over the same twelve geometries. Solid curves and shaded pointwise 95% simulation intervals "
        "show Gaussian fields generated from the descriptively fitted observation-space Matérn plus "
        "nugget covariance, then standardised separately on each sampled geometry. Twelve qualifying "
        "storm geometries (40–300 vectors; bounding-box diagonal at least 100 km), selected by a fixed "
        "hash rule, each receive 200 independent realisations; each simulation replicate averages "
        "equally across those geometries. The dotted curve is the input covariance model expressed "
        "as semivariance before finite-sample standardisation. This diagnostic uses a different "
        "geometry weighting from the full observed climatology: observations and simulations are "
        "compared on the same geometries, but this selected subset is not the climatology. It demonstrates sampling/normalisation "
        "effects, rather than providing a calibrated model-rejection envelope. Rainfall evolution "
        "and the LK tracker are not simulated in this check. "+common)
    for kind,caption in captions.items():(figdir/f'lk_variogram_{kind}_caption.txt').write_text(caption+'\n')
    identity={name:hashlib.sha256((out/name).read_bytes()).hexdigest()
              for name in ('metadata.json','field_statistics.npz','summary.json','sampling_check.json','geometry_samples.npz')}
    atomic_json(figdir/'lk_variogram_provenance.json',{'analysis_directory':str(out),'sha256':identity,
        'source_run':m['source_run'],'render_software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
