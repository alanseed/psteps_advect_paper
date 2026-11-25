"""Stage A: known-filter distortion, with no LK response estimation.

Full-grid variograms count every ordinary (non-periodic) pair via linear
correlation. Fourier filtering is periodic; these are different operations.
"""
import argparse
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.signal import correlate
from scipy.optimize import lsq_linear

from .cases_io import atomic_json
from .lk_variograms import clean
from .provenance import ROOT, ensure_writable
from .response_filters import (apply_filter, gaussian_response, disk_response,
    radial_basis, frequencies, pair_indices, semivariance, WAVELENGTHS)
from .spatial_structure import EDGES
from .synthetic_lk import sample
from .transport_inverse import checksum

ENGINEERING = Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_response/engineering_v2'
DEFAULT_ARCHIVE = ENGINEERING.parent/'filter_distortion_v2'
FILTERS = [('identity', 0.)] + [('gaussian', w) for w in (4.,8.,16.,32.)] + [('disk', w) for w in (4.,8.,15.,24.,40.)] + [('band', 0.)]
BAND = np.array([1., .95, .75, .4, .12, .02])
SPECTRAL_EDGES = np.r_[0., np.geomspace(1/250, np.sqrt(.5)+1e-9, 26)]


def full_geometry(shape, edges=EDGES):
    """All signed displacements within the last bin; zero excluded."""
    ny,nx=shape
    dy,dx=np.meshgrid(np.arange(1-ny,ny), np.arange(1-nx,nx), indexing='ij')
    distance=np.hypot(dy,dx)
    good=(distance>0)&(distance<=edges[-1])
    dy,dx,distance=dy[good],dx[good],distance[good]
    bins=np.minimum(np.searchsorted(edges,distance,side='right')-1,len(edges)-2)
    y0,x0=np.maximum(0,-dy),np.maximum(0,-dx)
    y1,x1=np.minimum(ny,ny-dy),np.minimum(nx,nx-dx)
    weight=(y1-y0)*(x1-x0)
    counts=np.bincount(bins,weights=weight,minlength=len(edges)-1)
    return dy,dx,bins,y0,x0,y1,x1,counts


def full_semivariance(field, geometry):
    """Exact pair-weighted isotropic semivariance without wrap-around pairs."""
    field=np.asarray(field,float)
    if field.ndim==2:field=field[None]
    dy,dx,bins,y0,x0,y1,x1,counts=geometry
    result=[]
    for a in field:
        # Centre first to avoid cancellation from large translation means.
        a=a-a.mean();ny,nx=a.shape
        integral=np.pad(np.cumsum(np.cumsum(a*a,axis=0),axis=1),((1,0),(1,0)))
        def rectangle(ya,xa,yb,xb):
            return integral[yb,xb]-integral[ya,xb]-integral[yb,xa]+integral[ya,xa]
        squares=rectangle(y0,x0,y1,x1)+rectangle(y0+dy,x0+dx,y1+dy,x1+dx)
        products=correlate(a,a,mode='full',method='fft')[dy+ny-1,dx+nx-1]
        sums=np.bincount(bins,weights=(squares-2*products)/2,minlength=len(counts))
        result.append(np.divide(sums,counts,out=np.full_like(sums,np.nan),where=counts>0))
    # Both orientations count twice. They give the same mean as unordered pairs.
    return np.array(result)


def moments(truth, filtered):
    """Axes (..., samples); physical moments, including bias and signed covariance."""
    difference=filtered-truth
    tv=truth.var(axis=-1);fv=filtered.var(axis=-1);dv=difference.var(axis=-1)
    covariance=np.mean((difference-difference.mean(axis=-1,keepdims=True))*(truth-truth.mean(axis=-1,keepdims=True)),axis=-1)
    return np.stack([tv,fv,dv,np.mean(difference*difference,axis=-1),difference.mean(axis=-1),covariance],axis=-1)


def responses(shape):
    basis=radial_basis(shape)
    out=[]
    for kind,width in FILTERS:
        if kind=='identity':h=np.ones(shape)
        elif kind=='gaussian':h=gaussian_response(shape,width)
        elif kind=='disk':h=disk_response(shape,width)
        else:h=np.einsum('i,iyx->yx',BAND,basis);h[0,0]=1
        out.append(h)
    return np.array(out)


def representation(h,basis):
    """Fixed kernel approximation, equal Fourier-cell weights, no truth fitting.

    Nonnegative gains reproduce the engineering model constraint; a signed disk
    response can therefore have irreducible error in this representation.
    """
    non_dc=frequencies(h.shape)>0
    design=basis[:,non_dc].T
    fit=lsq_linear(design,h[non_dc],bounds=(0.,2.),tol=1e-12)
    approx=np.einsum('i,iyx->yx',fit.x,basis);approx[0,0]=1
    return approx,dict(gains=fit.x,success=bool(fit.success),
        amplitude_rmse=float(np.sqrt(np.mean((approx[non_dc]-h[non_dc])**2))))


def calculate(archive):
    inv_path=ENGINEERING/'reuse_inventory.json'
    inv=json.loads(inv_path.read_text())
    config=dict(stage='A: known filter distortion only',filters=FILTERS,
        gaussian_width='sigma in km',disk_width='radius in km',
        grid_km=1,shape=[250,250],variogram_edges_km=EDGES,
        moments=['truth_variance','filtered_variance','distortion_variance','distortion_mse','distortion_bias','cov_distortion_truth'],
        field_order=['truth','filtered','distortion'],spectral_edges_cycles_per_km=SPECTRAL_EDGES,
        input_inventory=str(inv_path),input_inventory_sha256=checksum(inv_path),
        source_precision='Historical float32 finite-interval grid decoded to float64; engineering precision audit applies.',
        spectral_convention='Variance contribution per Fourier cell abs(FFT(centered))**2 / N**2; DC excluded.',
        representation='Nonnegative six-band gains [0,2], equal Fourier-cell least squares, fixed independently of truth.',
        interpretation='64 independent member blocks, three paired betas, one rain environment; not LK response estimation.')
    atomic_json(archive/'experiment.json',clean(config))
    shutil.copy2(inv_path,archive/'input_inventory.json')
    hs=responses((250,250));basis=radial_basis((250,250))
    approximations=[];fits=[]
    for h in hs:
        a,fit=representation(h,basis);approximations.append(a);fits.append(fit)
    fullg=full_geometry((250,250));f=frequencies((250,250))
    sb=np.minimum(np.searchsorted(SPECTRAL_EDGES,f,side='right')-1,len(SPECTRAL_EDGES)-2)
    non_dc=f>0
    all_m=[];all_sf=[];all_spectra=[];all_approx=[];pairs=[];support=[]
    checks=dict(mean=0.,variance_identity=0.,parseval=0.,identity=0.,representation_parseval=0.)
    representative=None
    for index,record in enumerate(inv['selected']):
        if checksum(Path(record['path']))!=record['sha256']:raise ValueError('Changed source payload')
        with np.load(record['path'],allow_pickle=False) as z:
            truth=z['interval_velocity'].astype(float)
            xy=z['xy'][~z['outlier_mask']].astype(float)
        geometry=pair_indices(xy);count=np.bincount(geometry[2],minlength=len(EDGES)-1)
        ts=sample(truth,xy);tfull=full_semivariance(truth,fullg)
        tsmall=semivariance(ts,geometry)[0]
        ft=np.fft.fft2(truth-truth.mean((1,2),keepdims=True));power=abs(ft)**2/250**4;power[:,0,0]=0
        metrics=[];curves=[];spectra=[];approx_metrics=[]
        for hi,h in enumerate(hs):
            filtered=apply_filter(truth,h);distortion=filtered-truth;fs=sample(filtered,xy)
            fm=moments(truth.reshape(2,-1),filtered.reshape(2,-1))
            sm=moments(ts.T,fs.T) if len(xy)>=20 else np.full_like(fm,np.nan)
            metrics.append([fm,sm])
            curves.append([[tfull,full_semivariance(filtered,fullg),full_semivariance(distortion,fullg)],
                           [tsmall,semivariance(fs,geometry)[0],semivariance(fs-ts,geometry)[0]]])
            spectral=[]
            for factor in (np.ones_like(h),h*h,(h-1)**2):
                spectral.append([np.bincount(sb[non_dc],weights=(p*factor)[non_dc],minlength=len(SPECTRAL_EDGES)-1) for p in power])
            spectra.append(spectral)
            approx=apply_filter(truth,approximations[hi]);approx_error=approx-filtered
            approximation_mse=np.mean(approx_error**2,(1,2))
            approx_metrics.append([approximation_mse,np.mean(sample(approx_error,xy)**2,axis=0) if len(xy)>=20 else [np.nan]*2])
            checks['mean']=max(checks['mean'],float(abs(filtered.mean((1,2))-truth.mean((1,2))).max()))
            checks['variance_identity']=max(checks['variance_identity'],float(abs(fm[:,1]-fm[:,0]-fm[:,2]-2*fm[:,5]).max()))
            checks['parseval']=max(checks['parseval'],float(abs(np.array(spectral).sum(-1)-np.stack([fm[:,0],fm[:,1],fm[:,2]])).max()))
            checks['representation_parseval']=max(checks['representation_parseval'],float(abs(approximation_mse-np.sum(power*(approximations[hi]-h)**2,axis=(1,2))).max()))
            if hi==0:checks['identity']=max(checks['identity'],float(abs(distortion).max()))
        if record['cohort']==0 and record['member']==5 and record['beta']==2.7:
            representative=dict(truth=truth,xy=xy,gaussian=apply_filter(truth,hs[2]),disk=apply_filter(truth,hs[7]))
        all_m.append(metrics);all_sf.append(curves);all_spectra.append(spectra);all_approx.append(approx_metrics)
        pairs.append(count);support.append(len(xy))
        if (index+1)%12==0:print(f'Filter distortion: {index+1}/{len(inv["selected"])}',flush=True)
    arrays=dict(moments=np.array(all_m),variograms=np.array(all_sf),spectra=np.array(all_spectra),
        approximation_mse=np.array(all_approx),pair_counts=np.array(pairs),support=np.array(support),
        beta=np.array([r['beta'] for r in inv['selected']]),cohort=np.array([r['cohort'] for r in inv['selected']]),
        member=np.array([r['member'] for r in inv['selected']]))
    np.savez_compressed(archive/'measurements.npz',**arrays)
    np.savez_compressed(archive/'representative.npz',**representative)
    atomic_json(archive/'audit.json',clean(dict(checks=checks,representation=fits,
        full_grid_unordered_pair_counts=fullg[-1]/2,source_payloads=len(inv['selected']))))
    return arrays


def summarise(arrays):
    m=arrays['moments'];rows=[]
    rng=np.random.default_rng(2026112402)
    for beta in np.unique(arrays['beta']):
        chosen=arrays['beta']==beta
        # Each beta has one field in each of 64 independent blocks. Components
        # are combined within a block, never resampled as independent replicates.
        for hi,(kind,width) in enumerate(FILTERS):
            row=dict(beta=beta,filter=kind,width_km=width)
            for si,label in enumerate(('full','sampled')):
                a=m[chosen,hi,si];den=a[:,:,0]
                retention=np.mean(a[:,:,1]/den,axis=1)
                mse=np.mean(a[:,:,3]/den,axis=1)
                draw=rng.integers(0,len(mse),size=(1000,len(mse)))
                row[label]=dict(median_variance_retention=np.nanmedian(retention),
                    median_distortion_mse_over_truth_variance=np.nanmedian(mse),
                    median_mse_bootstrap_95=np.nanpercentile(np.nanmedian(mse[draw],axis=1),[2.5,97.5]),
                    distortion_mse_p10_p90=np.nanpercentile(mse,[10,90]),
                    median_physical_rmse_m_s=np.nanmedian(np.sqrt(np.mean(a[:,:,3],axis=1))),
                    max_absolute_distortion_bias_m_s=np.nanmax(abs(a[:,:,4])))
            # Common full-grid truth variance separates support effects from
            # normalization changes induced by sampling the rain-conditioned set.
            common=m[chosen,hi,0,:,0]
            sample_mse=np.mean(m[chosen,hi,1,:,3]/common,axis=1)
            full_mse=np.mean(m[chosen,hi,0,:,3]/common,axis=1)
            eligible=np.isfinite(sample_mse)
            row['sampled_supported_blocks']=int(eligible.sum())
            row['sampled_mse_common_normalisation']=np.nanmedian(sample_mse)
            row['matched_full_mse_common_normalisation']=np.median(full_mse[eligible])
            if hi>0:
                ratios=sample_mse[eligible]/full_mse[eligible]
                row['sampling_mse_ratio_median_p10_p90']=np.percentile(ratios,[50,10,90])
            row['representation_mse_over_truth_variance']=np.nanmedian(np.mean(arrays['approximation_mse'][chosen,hi,0]/common,axis=1))
            rows.append(row)
    return dict(status='Stage A complete; known-filter controls only',rows=rows,
        independent_blocks=64,paired_beta_conditions=3,rain_environments=1,
        moment_support_gate=20,support_counts_by_beta={str(beta):int(np.sum((arrays['beta']==beta)&(arrays['support']>=20))) for beta in np.unique(arrays['beta'])},
        support_min=int(arrays['support'].min()),support_max=int(arrays['support'].max()),
        scope='No LK response fitted; accepted LK locations used only for sampling. Percentile spread is not confidence in an LK filter.')


def figures(arrays,archive):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    output=ROOT/'figs';output.mkdir(exist_ok=True)
    def save(fig,name,caption):
        for ext in ('pdf','png'):fig.savefig(output/f'{name}.{ext}',dpi=400,bbox_inches='tight')
        (output/f'{name}_caption.txt').write_text(caption+'\n')
        atomic_json(output/f'{name}_provenance.json',dict(archive=str(archive),measurements_sha256=checksum(archive/'measurements.npz'),source_sha256=checksum(Path(__file__))))
        plt.close(fig)
    with np.load(archive/'representative.npz') as z:
        fig,axs=plt.subplots(2,3,figsize=(7.1,4.6),sharex=True,sharey=True)
        for row,kind in enumerate(('gaussian','disk')):
            t=z['truth'][0];filtered=z[kind][0];d=filtered-t
            for col,a in enumerate((t,filtered,d)):
                ax=axs[row,col]
                im=ax.imshow(a,origin='upper',extent=(0,250,250,0),cmap='gray',vmin=(-3 if col==2 else 0),vmax=(3 if col==2 else 9))
                ax.set_title(('Truth','Filtered','Difference')[col] if row==0 else '')
                if col==0:ax.set_ylabel(('Gaussian\n' if row==0 else 'Circular average\n')+'y (km)')
                if row==1:ax.set_xlabel('x (km)')
                if col in (1,2):fig.colorbar(im,ax=ax,fraction=.045,pad=.025,label='m/s')
        fig.tight_layout()
        save(fig,'filter_distortion_maps','Known-filter distortion of finite-interval U apparent motion for one archived beta=2.7 member (cohort 0, member 5). Rows: Gaussian sigma=8 km and circular average radius=15 km. Columns: original truth, filtered truth, filtered-minus-original distortion. Truth and filtered panels share 0–9 m/s limits; difference panels use −3–3 m/s. Filtering is periodic on the 250-km, 1-km grid, preserves the mean and does not renormalise variance. No LK estimates enter these maps. The two rows reuse the same truth and are not independent realizations.')
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.0),sharex='col')
    styles={2.3:(':','0.55'),2.7:('--','0.3'),3.1:('-','0')}
    for col,kind in enumerate(('gaussian','disk')):
        indices=[i for i,(k,w) in enumerate(FILTERS) if k==kind];widths=[FILTERS[i][1] for i in indices]
        for beta,(style,color) in styles.items():
            pick=(arrays['beta']==beta)&(arrays['support']>=20);m=arrays['moments'][pick]
            for row,metric in enumerate((1,3)):
                full=np.mean(m[:,indices][:,:,0,:,metric]/m[:,indices][:,:,0,:,0],axis=-1)
                sparse=np.mean(m[:,indices][:,:,1,:,metric]/m[:,indices][:,:,0,:,0],axis=-1)
                axs[row,col].plot(widths,np.median(full,axis=0),ls=style,color=color,label=f'$\\beta={beta}$')
                axs[row,col].plot(widths,np.median(sparse,axis=0),ls='none',marker='o',ms=3,color=color)
                if beta==2.7:
                    lo,hi=np.percentile(full,[10,90],axis=0);axs[row,col].fill_between(widths,lo,hi,color='0.85',zorder=0)
        axs[0,col].set_title('Gaussian' if col==0 else 'Circular average')
        axs[1,col].set_xlabel('Sigma (km)' if col==0 else 'Radius (km)')
    axs[0,0].set_ylabel('Variance / truth variance');axs[1,0].set_ylabel('Distortion MSE / truth variance')
    axs[0,0].legend(frameon=False);fig.tight_layout()
    save(fig,'filter_distortion_width','Known-filter variance retention (top) and distortion mean square (bottom), normalized by each component’s complete-grid truth variance before averaging U and V within a member. Lines: complete-grid medians restricted to the blocks with at least 20 accepted LK locations; points: matched-location medians from those same blocks using the same complete-grid normalizer. Shading: 10th–90th percentile block spread for beta=2.7 complete-grid results on this eligible subset, not a confidence interval. Gaussian sigma and circular-average radius are distinct width definitions. Each block shares its truth across filters and paired beta conditions. No variance renormalisation or LK velocity estimates are used; sampling locations remain conditioned on the archived LK feature selection. These controls do not identify an LK filter.')
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.1),sharey=True)
    h=(EDGES[:-1]+EDGES[1:])/2;pick=arrays['beta']==2.7
    for ax,hi,title in zip(axs,(2,7),('Gaussian','Circular average')):
        for component,label,style in ((0,'Truth','-'),(1,'Filtered','--'),(2,'Difference',':')):
            # arrays: trial, filter, support, field, component, bin
            v=arrays['variograms'][pick,hi,:,component]/arrays['moments'][pick,hi,0,:,0][:,None,:,None]
            full=np.mean(v[:,0],axis=1);small=np.mean(v[:,1],axis=1)
            ax.plot(h,np.median(full,axis=0),style,color='black',label=label)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                ax.plot(h,np.nanmedian(small,axis=0),ls='none',marker='o',ms=2.5,color='0.5')
            if component==2:
                lo,up=np.percentile(full,[10,90],axis=0);ax.fill_between(h,lo,up,color='0.87')
        ax.set(xscale='log',yscale='log',xlabel='Separation (km)',title=title,xlim=(2,125))
    axs[0].set_ylabel('Semivariance / truth variance');axs[0].legend(frameon=False);fig.tight_layout()
    save(fig,'filter_distortion_structure','Ordinary isotropic semivariograms for beta=2.7 truth, known-filter output and their difference: Gaussian sigma=8 km (left), circular-average radius=15 km (right). Lines are medians of 64 independent blocks; U and V semivariances are divided by their own complete-grid truth variance and averaged within each block. Grey points repeat the calculation at the archived accepted LK locations with at least 20 vectors and 30 pairs per bin. Full-grid lines use all 64 blocks, whereas available sparse blocks vary by bin; their median differences therefore also reflect missing-field selection. Paired sampling ratios are reported separately in the numerical summary. Grey bands show the complete-grid difference-field 10th–90th percentile spread. Full-grid curves include every ordinary pair; neither support uses wrap-around pairs. Filtering itself is periodic. Bins span 0–125 km; principal comparisons use 5–100 km. Independent medians do not obey an additive variogram identity, and the difference curve is not an independent noise nugget. No LK velocity estimates enter these curves.')


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,default=DEFAULT_ARCHIVE)
    parser.add_argument('--render-only',action='store_true',help='Render saved measurements without repeating calculations')
    args=parser.parse_args();archive=args.archive;ensure_writable(archive)
    if args.render_only:
        before=checksum(archive/'measurements.npz')
        with np.load(archive/'measurements.npz',allow_pickle=False) as bank:
            arrays={key:bank[key] for key in bank.files}
        figures(arrays,archive)
        assert checksum(archive/'measurements.npz')==before
        shutil.copy2(__file__,archive/'source/filter_distortion_reporting.py')
        atomic_json(archive/'status.json',dict(complete=True,stage='A',lk_response_fitted=False,
            measurements_sha256=before,reporting_source_sha256=checksum(Path(__file__))))
        print(f'Stage A figures complete: {archive}',flush=True)
        return
    if archive.exists():raise FileExistsError('Use a new archive; existing results are immutable')
    archive.mkdir(parents=True);(archive/'source').mkdir()
    shutil.copy2(__file__,archive/'source'/Path(__file__).name)
    shutil.copy2(ROOT/'src/psteps_advect/response_filters.py',archive/'source/response_filters.py')
    arrays=calculate(archive);atomic_json(archive/'summary.json',clean(summarise(arrays)))
    figures(arrays,archive)
    atomic_json(archive/'status.json',{'complete':True,'stage':'A','lk_response_fitted':False})
    print(f'Stage A complete: {archive}',flush=True)


if __name__=='__main__':main()
