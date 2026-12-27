"""Render the three supplementary figures from july_synthetic_diagnostics.py outputs."""
import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np

from july_synthetic_diagnostics import OUT, MEMBERS, THRESHOLDS, DISTANCES, BAND, EDGES

DEST = Path(__file__).resolve().parents[1] / 'figs/paper_figs'
BLUE, ORANGE, BLACK = '#176b86', '#aa5127', '#232323'
plt.rcParams.update({'font.size':8,'axes.titlesize':9,'pdf.fonttype':42,'axes.linewidth':.6,
                     'xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,
                     'axes.spines.right':False})


def save(fig, name, caption, prefix):
    base = DEST / (prefix + name)
    for ext in ['pdf','png']:
        fig.savefig(base.with_suffix('.'+ext),dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.08)
    base.with_name(base.name+'_caption.txt').write_text(caption+'\n')
    plt.close(fig)


def maps(obs, ensemble, case, prefix, selected, *, matern=False):
    fig, axes = plt.subplots(2,3,figsize=(7.5,5.8),sharex=True,sharey=True,layout='constrained')
    limits = [0,1,2,4,8,16,32,64,128]
    cmap = ListedColormap(['#fff','#d5eff0','#95d6cd','#4ab6a6','#19888b','#396297','#724794','#982f67'])
    cmap.set_bad('#d2d2d2')
    cmap.set_over('#53103e')
    norm=BoundaryNorm(limits,cmap.N)
    if selected:
        from pysteps_param.rain_style import CMAP, NORM, CLEVS
        cmap,norm,limits=CMAP,NORM,CLEVS
    loops=[]
    for i, (data,name) in enumerate(zip([obs,*ensemble[:2]],['Terry Hills radar','Realisation 1','Realisation 2'])):
        a,b = axes[:,i]
        field = data['after']
        wet = np.ma.masked_invalid(np.where(np.isfinite(field),field>=0,np.nan))
        rain = np.where(field<0,0.,10**(field/10))
        if selected:
            pic=a.pcolormesh(rain,cmap=cmap,norm=norm,shading='auto',rasterized=True)
            a.set_aspect('equal')
        else:
            pic=a.imshow(rain,cmap=cmap,norm=norm,origin='lower',interpolation='nearest')
            a.contour(wet,levels=[.5],colors='#677c7c',linewidths=.23,alpha=.8)
        b.imshow(wet,origin='lower',cmap=ListedColormap(['white','#e5f4f2']).with_extremes(bad='#d2d2d2'),
                 interpolation='nearest',vmin=0,vmax=1)
        b.contour(wet,levels=[.5],colors='#82a4a4',linewidths=.4)
        xy = data['xy']
        b.scatter(*xy.T,s=1.7,color=BLUE,linewidths=0)
        ix=np.arange(12,250,25)
        flow=data['forward'][:,ix][:,:,ix]
        q=b.quiver(ix,ix,*flow,angles='xy',scale_units='xy',scale=1.15,width=.005,color=BLACK)
        if selected:
            from select_july_circulation import strongest
            loop=strongest(data['forward'],xy)
            loops.append(loop)
            if loop:
                b.add_patch(Circle((loop["x"],loop["y"]),40,fill=False,
                                   linestyle="--",linewidth=1.0,color="#a53964",zorder=4))
        if i==0:
            b.add_patch(Rectangle((.018,.017),.345,.085,transform=b.transAxes,
                                  color='white',alpha=.96,zorder=5,lw=0))
            b.quiverkey(q,.09,.057,10,'10 m s$^{-1}$',coordinates='axes',labelpos='E',zorder=6,
                        fontproperties={'size':7})
        if selected:
            a.set_title('Terrey Hills radar' if i==0 else name)
        else:
            a.set_title(f'({chr(97+i)})  {name}',loc='left')
            b.set_title(f'({chr(100+i)})  {len(xy)} accepted tracks',loc='left')
        b.set_xlabel('Grid x (km)')
        for ax in (a,b):
            ax.set(xlim=(-.5,249.5),ylim=(-.5,249.5),xticks=[0,50,100,150,200],yticks=[0,50,100,150,200])
            ax.tick_params(length=2)
    for ax in axes[:,0]:
        ax.set_ylabel('Grid y (km)')
    bar=fig.colorbar(pic,ax=axes,location='bottom',shrink=.78,aspect=40,pad=.02,ticks=limits,extend='max')
    bar.set_label('Rain rate (mm h$^{-1}$)')
    time=datetime.fromisoformat(case['time_utc'])
    start=time-timedelta(minutes=5)
    date=f'{start:%H:%M UTC on %d %B} to {time:%H:%M UTC on %d %B %Y}'
    mean_u,mean_v=case['mean']
    sd_u,sd_v=case['sd']
    selection=''
    if selected:
        rotation='clockwise' if selected['speed']<0 else 'anticlockwise'
        selection=(f"Dashed circles mark the strongest supported loop in each displayed analysis. Circles of 40 km radius were tested on a 10 km grid, requiring at least four of eight samples per quadrant within 15 km of a track and a common sign of quadrant-mean tangential velocity after removing translation. "
                   f"The archived forward reconstruction gives a mean tangential speed of {abs(selected['speed']):.2f} m s⁻¹ {rotation} around the loop. "
                   f"{selected['near']} of 32 perimeter samples fall within 15 km of an accepted forward track origin. "
                   "The generator matches the component moments and samples spatial phases independently of the radar circulation. ")
        labels=[f"{abs(loop['speed']):.2f} m s⁻¹ "+('clockwise' if loop['speed']<0 else 'anticlockwise')
                if loop else 'no qualifying circle' for loop in loops]
        counts=', '.join(str(len(data['xy'])) for data in [obs,*ensemble[:2]])
        selection+=f'The lower panels show {counts} accepted tracks from left to right. The corresponding loop means are '+', '.join(labels)+'.'
    members = ('two independently seeded realisations' if matern else
               'the first two of 36 independently seeded realisations')
    moment_source = (f"the {case['accepted_forward_vectors']} accepted forward LK vectors’"
                     if matern else "the archived forward motion reconstruction’s")
    generator = ('Latent transport uses independent Gaussian Matérn component fields '
                 '(smoothness 0.20, range parameter 100 km), cropped from a 750 km parent. '
                 if matern else 'The motion spectral slope magnitude of 2.7 is prescribed. ')
    save(fig,'maps','Rainfall and apparent rainfall motion on the 250 × 250 km Terrey Hills grid. '
         f'The radar pair spans {date}. '
         f'The two synthetic columns show {members}, using the later field of each evolving pair. '
         'The upper row shows rainfall at 1 km resolution. In the lower row, contours enclose rain of at least 1 mm h⁻¹. White denotes valid subthreshold rainfall and grey denotes unavailable inflow. '
         'Dots mark accepted backward Lucas–Kanade track origins on the later image. Arrows, spaced every 25 km, show the negative of the backward Matérn ordinary-kriging velocity, plotted in the direction of forward rainfall-pattern motion. '
         'Arrows extend beyond local track support. Coordinates are relative to the first grid-cell centre. '
         f'The simulations use the July rainfall fit and {moment_source} component means ({mean_u:.2f}, {mean_v:.2f} m s⁻¹) and standard deviations ({sd_u:.2f}, {sd_v:.2f} m s⁻¹). '
         +generator+'Spatial phases are independently generated. '+selection.strip(),prefix)


def panelset(panels=None):
    if panels:
        fig,axes=plt.subplots(1,panels,figsize=(7.4,2.75),layout='constrained')
        return fig,axes,None
    fig=plt.figure(figsize=(8.2,4.45),layout='constrained')
    grid=fig.add_gridspec(2,3,height_ratios=[2.6,1.1],hspace=.18,wspace=.12)
    axes=[fig.add_subplot(grid[0,i]) for i in range(3)]
    return fig,axes,fig.add_subplot(grid[1,:])


def band(ax,x,values,color=BLUE,style='-',label='Evolving'):
    values=np.asarray(values)
    keep=np.any(np.isfinite(values),axis=0)
    low,mid,high=np.nanquantile(values[:,keep],[.05,.5,.95],axis=0)
    ax.fill_between(x[keep],low,high,color=color,alpha=.16,linewidth=0)
    ax.plot(x[keep],mid,style,color=color,lw=1.5,label=label)


def observed(ax,x,y):
    ax.plot(x,y,color=BLACK,lw=1.3,label='Radar',zorder=4)


def strip(ax,rows,col,july,title):
    for y,(key,color) in enumerate(zip(['E5','E2','Radar'],[ORANGE,BLUE,BLACK])):
        values=np.array([r[col] for r in rows if r[0]==key])
        lo,mid,hi=np.quantile(values,[.05,.5,.95])*100
        ax.plot([lo,hi],[y,y],color=color,lw=3,solid_capstyle='round')
        ax.plot(mid,y,'o',ms=5,color=color)
    ax.axvline(july*100,color='#944171',ls='--',lw=1.2,label='July pair')
    ax.set(yticks=range(3),yticklabels=['E5 evolving','E2 transport','Radar archive'],ylim=(-.55,3.05),xlabel=title)
    ax.grid(axis='x',alpha=.17)
    ax.annotate('July pair', (july*100,2.70), xytext=(4,0), textcoords='offset points',
                va='center',color='#823863',fontsize=7)
    ax.set_title('(d)  Experiment and archive context',loc='left')


CONTEXT = (' In (d), dots and lines give medians and 5th–95th percentiles. The radar sample uses the middle eligible time '
           'in each of 107 storms (chronological order, five-minute archive pairs with vectors). The E2 transport-only and E5 evolving samples '
           'each contain 192 archived members, one per environment and independent rainfall block, at motion slope magnitude 2.7. '
           'E2 uses the middle component amplitude and E5 uses the lower amplitude and median evolution setting. The dashed line locates the selected July pair.')


def rain(obs,ens,rows,case,prefix):
    grey=rows is None
    evolving=dict(color='.30',style='--') if grey else {}
    rp=case['parameters']
    date=datetime.fromisoformat(case['time_utc']).strftime('%d %B %Y at %H:%M UTC')
    fig,axes,context=panelset(3 if grey else None)
    a,b,c=axes
    for ax,x,key in [(a,THRESHOLDS,'exceed'),(b,obs['wave'],'psd')]:
        band(ax,x,[v[key] for v in ens],**evolving)
        observed(ax,x,obs[key])
        ax.set_xscale('log')
    a.set(xlabel='Rain rate (mm h$^{-1}$)',ylabel='Fraction of wet pixels',yscale='log',ylim=(.0003,1.3))
    wet=np.quantile([v['wet'] for v in ens],[.05,.5,.95])*100
    a.text(.04,.04,f"Wet area\nRadar {100*obs['wet']:.1f}%\nSynthetic {wet[1]:.1f}%\n({wet[0]:.1f}–{wet[2]:.1f}%)",
           transform=a.transAxes,fontsize=7,va='bottom')
    b.set(xlabel='Wavelength (km)',ylabel='Normalised power (dB)')
    wave=1/BAND['central_freqs']
    band(c,wave,[v['control_corr'] for v in ens],'.50' if grey else ORANGE,':' if grey else '--','Transport only')
    band(c,wave,[v['corr'] for v in ens],**evolving)
    observed(c,wave,obs['corr'])
    c.set(xscale='log',xlabel='Cascade wavelength (km)',ylabel='Correlation',ylim=(0,1.04))
    c.legend(frameon=False,fontsize=7,loc='lower right')
    for ax,title in zip(axes,['(a)  Wet-pixel exceedance','(b)  Rainfall spectrum','(c)  Five-minute persistence']):
        ax.set_title(title,loc='left')
        ax.grid(alpha=.16)
    if not grey:
        strip(context,rows,3,obs['wet'],'Wet area (% of valid grid)')
    key=('Solid black gives radar, dashed grey gives the evolving median and dotted grey gives the transport-only median. Shading spans the pointwise 5th–95th percentiles. ' if grey else 'Lines and shaded bands give the ensemble median and pointwise 5th–95th percentiles. ')
    save(fig,'rainfall',f'Rainfall intensity, spatial structure and five-minute Lagrangian persistence in the radar pair ending on {date} and 36 case-conditioned simulations. '
         +key+'(a) Fraction of pixels with rain ≥1 mm h⁻¹ that reach each rate; the inset reports wet area as a percentage of valid pixels. '
         f'(b) Annular mean Fourier power of the unit-variance dBR field, with the valid mean removed and missing anomalies set to zero. The fitted July inputs were a wet fraction of {rp["rain_fraction"]:.4f}, latent mean and SD of {rp["mean_db"]:.2f} and {rp["stdev_db"]:.2f} dBR, and spectral slopes of {rp["beta_1"]:.2f} and {rp["beta_2"]:.2f} with a 15 km break. '
         '(c) The earlier field is sampled at source coordinates estimated from backward LK and ordinary kriging. The aligned fields are decomposed into seven Gaussian cascade bands; correlations use pixels at least 10 km from invalid support and grid edges. '
         f'The curves compare native transport only and transport with AR(2) evolution, forked from the same field after twelve five-minute updates. The temporal input is the archived July correlation-time parameter ({case["lag_minutes"]:.0f} min). '
         'The radar threshold is applied to both synthetic endpoints before tracking and scoring. The measured curves include tracking and interpolation effects.'+('' if grey else CONTEXT),prefix)


def motion(obs,ens,rows,case,prefix, *, matern=False):
    grey=rows is None
    date=datetime.fromisoformat(case['time_utc']).strftime('%d %B %Y at %H:%M UTC')
    fig,axes,context=panelset(2 if grey else None)
    x=(EDGES[1:]+EDGES[:-1])/2
    for k,ax in enumerate(axes[:2]):
        band(ax,x,[v['gamma'][k] for v in ens],color='.30' if grey else BLUE,style='--' if grey else '-')
        native=np.array([v['native_gamma'][k] for v in ens])
        keep=np.any(np.isfinite(native),axis=0)
        ax.plot(x[keep],np.nanmedian(native[:,keep],axis=0),':' if grey else '--',lw=1.3,color='.45' if grey else ORANGE,label='Native input')
        observed(ax,x,obs['gamma'][k])
        ax.set(yscale='log',xlabel='Track separation (km)',ylabel='Semivariance (m² s⁻²)')
        ax.set_title(['(a)  Eastward component','(b)  Northward component'][k],loc='left')
    lo=min(ax.get_ylim()[0] for ax in axes[:2])
    hi=max(ax.get_ylim()[1] for ax in axes[:2])
    for ax in axes[:2]:
        ax.set_ylim(lo,hi)
    axes[0].legend(frameon=False,fontsize=7,loc='upper left')
    for ax in axes:
        ax.grid(alpha=.16)
    if grey:
        conditioning = ('Each synthetic rainfall pair was transported using a Gaussian Matérn velocity field '
                        'with smoothness 0.20 and range parameter 100 km. The component means and standard '
                        'deviations were matched to the accepted forward radar tracks. ' if matern else '')
        save(fig,'motion',f'Spatial structure of apparent rainfall motion for the radar pair ending on {date} and 36 case-conditioned realisations. '
             + conditioning + 'Panels (a) and (b) show the eastward and northward component semivariograms on a common logarithmic scale. Each value is half the mean squared difference between accepted backward Lucas–Kanade component velocities within a separation bin, before kriging. '
             'The solid black line gives radar. The dashed line and shading give the synthetic median and pointwise 5th–95th percentiles after applying the radar threshold of 1 mm h⁻¹. The dotted line gives the median for the same pairs tracked on the native evolution-model fields, which retain subthreshold texture. '
             f'The radar pair has {int(obs["counts"][0])} track pairs below 5 km and {int(obs["counts"][1:].min())}–{int(obs["counts"].max())} pairs per bin at larger separations.',prefix)
        return
    c=axes[2]
    band(c,DISTANCES,[v['coverage'] for v in ens])
    observed(c,DISTANCES,obs['coverage'])
    c.set(xlabel='Distance to nearest track (km)',ylabel='Fraction of wet pixels',ylim=(0,1.04))
    c.set_title('(c)  Coverage within rain',loc='left')
    strip(context,rows,4,obs['coverage'][10],'Wet pixels within 10 km of an accepted track (%)')
    save(fig,'motion',f'Spatial variability and sampling of apparent motion in the radar pair ending on {date} and case-conditioned simulations. '
         '(a,b) Half the mean squared difference between accepted backward LK component velocities in each separation bin, calculated before kriging. '
         'The black curve is radar. Blue is the median and pointwise 5th–95th percentile range of 36 evolving members processed at the radar threshold. '
         'The dashed ochre curve gives the median for the same synthetic pairs tracked on their native evolution-model input, which retains subthreshold texture. '
         f'The radar pair has {int(obs["counts"][0])} pairs below 5 km and {int(obs["counts"][1:].min())}–{int(obs["counts"].max())} pairs per bin at larger separations. '
         '(c) Cumulative fraction of wet pixels at the later time within the indicated distance of an accepted backward track origin. '
         '(d) Coverage at 10 km uses fresh backward radar tracks and the actual archived accepted tracks for E2 and E5, before spatial error-scoring restrictions.'+CONTEXT,prefix)


def main():
    def load(path):
        with np.load(path) as data:
            return dict(data)
    parser=argparse.ArgumentParser()
    parser.add_argument('--circulation',action='store_true')
    parser.add_argument('--matern-motion', action='store_true',
                        help='Render Supplementary Figure 8 from the corrected July ensemble.')
    args=parser.parse_args()
    if args.matern_motion:
        directory=OUT.with_name('july_circulation_matern_sparse_maps_v1')
        case=json.loads((directory/'inputs.json').read_text())
        original=OUT.with_name('july_circulation_supplement_v1')
        observed_case=json.loads((original/'inputs.json').read_text())
        assert case['time_utc']==observed_case['time_utc'] and case['members']==MEMBERS
        ensemble=[]
        for i in range(MEMBERS):
            with np.load(directory/f'member_{i:02}.npz') as member:
                latent=member['latent_velocity_m_s']
                np.testing.assert_allclose(latent.mean((1,2)), case['mean'], atol=1e-12)
                np.testing.assert_allclose(latent.std((1,2)), case['sd'], atol=1e-12)
                ensemble.append({k:member[k] for k in ('gamma','native_gamma')})
        with np.load(original/'radar.npz') as radar:
            motion(radar,ensemble,None,case,'supp_figure_july_circulation_matern_',matern=True)
        return
    circulation=args.circulation
    directory=OUT.with_name('july_circulation_supplement_v1') if circulation else OUT
    prefix='supp_figure_july_circulation_' if circulation else 'supp_figure_july_synthetic_'
    case=json.loads((directory/'inputs.json').read_text())
    selected=None
    if circulation:
        entries=json.loads((directory/'selection.json').read_text())
        selected=next(r['best'] for r in entries if r['time']==case['time_utc'])
    obs=load(directory/'radar.npz')
    ens=[load(directory/f'member_{i:02}.npz') for i in range(MEMBERS)]
    rows=None
    if not circulation:
        rows=json.loads((OUT/'context.json').read_text())
        assert [sum(r[0]==k for r in rows) for k in ['Radar','E2','E5']]==[107,192,192]
    maps(obs,ens,case,prefix,selected)
    rain(obs,ens,rows,case,prefix)
    motion(obs,ens,rows,case,prefix)


if __name__=='__main__':
    main()
