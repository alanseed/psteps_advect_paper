"""Publication figures for paired structure-function moment-order sweeps."""
import hashlib
from pathlib import Path
import numpy as np
from .cases_io import atomic_json


def render(out,summary,figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
        'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
    figdir.mkdir(parents=True,exist_ok=True)
    q=np.array(summary['metadata']['orders']);records=summary['results']['accepted']
    shared=records['shared']['windows']['30-100'];H=shared['q2_H']
    fig,axes=plt.subplots(1,2,figsize=(7.1,3),layout='constrained')
    for name,color,style in (('U','.5','-'),('V','.5','--'),('shared','k','-')):
        r=records[name]['windows']['30-100'];z=np.array(r['exponents'])
        for c,ax in enumerate(axes):ax.plot(q,z if c==0 else z/q,color=color,ls=style,lw=1.1,label=name.capitalize())
    ci=np.array(shared['exponent_ci95'])
    axes[0].fill_between(q,*ci,color='.85',lw=0)
    axes[1].fill_between(q,ci[0]/q,ci[1]/q,color='.85',lw=0)
    axes[0].plot(q,q*H,'k:',lw=1,label='q=2 scaling reference')
    axes[1].axhline(H,color='k',ls=':',lw=1)
    for c,ax in enumerate(axes):
        y=np.array(shared['exponents'])/(q if c else 1)
        ax.scatter(q[q<=3],y[q<=3],s=13,color='k',zorder=3)
        ax.scatter(q[q>3],y[q>3],s=16,facecolors='white',edgecolors='k',zorder=3)
        ax.set(xlabel='Moment order q',xticks=q)
        ax.text(.03,.96,f'({chr(97+c)})',transform=ax.transAxes,va='top')
    axes[0].set_ylabel(r'$\zeta(q)$');axes[1].set_ylabel(r'$\zeta(q)/q$')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside upper center',ncol=4,frameon=False,fontsize=8)
    save(fig,figdir,'lk_q_scaling');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.1,3),layout='constrained')
    for offset,(window,color,marker) in zip((-.045,0,.045),(('30-100','k','o'),('40-100','.4','s'),('40-125','.65','^'))):
        r=records['shared']['windows'][window];z=np.array(r['exponents'])/q;ci=np.array(r['exponent_ci95'])/q
        ax.errorbar(q+offset,z,yerr=[z-ci[0],ci[1]-z],fmt=marker,color=color,ms=3,capsize=2,lw=.8,label=window.replace('-','–')+' km')
    ax.axhline(H,color='.3',ls=':',lw=1)
    ax.set(xlabel='Moment order q',ylabel=r'$\zeta(q)/q$',xticks=q)
    ax.legend(frameon=False,ncol=3,fontsize=8)
    save(fig,figdir,'lk_q_endpoint_sensitivity');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(7.1,3),layout='constrained')
    x=np.array(records['shared']['effective_distance_km'],float)
    functions=np.array(records['shared']['structure_functions'],float)
    styles=['-','--',':','-.',(0,(5,1)),(0,(3,1,1,1)),(0,(1,1))]
    for qi,order in enumerate(q):
        A=shared['fits'][qi]['amplitude_at_30km'];color=str(.65*(1-qi/(len(q)-1)))
        axes[0].plot(x,functions[qi],color=color,ls=styles[qi],lw=1,label=f'q={order:g}')
        axes[1].plot(x,(functions[qi]/A)**(1/order),color=color,ls=styles[qi],lw=1)
    for c,ax in enumerate(axes):
        ax.set(xscale='log',yscale='log',xlim=(5,125),xlabel='Separation (km)')
        ax.set_xticks([5,10,20,50,100],labels=['5','10','20','50','100'])
        ax.text(.03,.96,f'({chr(97+c)})',transform=ax.transAxes,va='top')
    axes[0].set_ylabel(r'$S_q(h)$');axes[1].set_ylabel(r'$[S_q(h)/A_q]^{1/q}$')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside upper center',ncol=7,frameon=False,fontsize=7)
    save(fig,figdir,'lk_q_structure_functions');plt.close(fig)
    m=summary['metadata']
    common=(f"Sparse LK apparent rainfall motion from {m['storms']} Sydney storms in 2025; source run "
        f"{m['source_run']}. U and V are projected-grid components of apparent rainfall-pattern motion "
        "over five minutes, influenced by growth, decay and tracking error; they are not wind velocities. "
        "Components are standardised separately within each valid time and population using population "
        "standard deviation (ddof=0). Within-time absolute increment moments are averaged equally over "
        "eligible valid times in each lag bin; the shared estimate averages U and V equally. "
        "All orders use exactly the same pairs and times, including zero increments, with at least "
        "20 vectors per population and 30 pairs per bin. Fits minimise equal-bin log residuals and "
        "average power-law predictions over observed within-bin pair distances using archived 0.5 km "
        "quadrature. No dense interpolation, Matérn fit, nugget subtraction or order-specific search "
        "for a scaling interval is applied. Intervals are pointwise 95% whole-storm bootstrap intervals "
        f"({m['bootstrap_replicates']:,} common resamples, seed {m['seed']}); they are not simultaneous "
        "or simple-scaling-null envelopes. Feature spacing is at least 5 km and the 31 km base LK window "
        "with a multiscale pyramid can affect spatial coherence. The primary interval spans less than "
        "a decade. These are observed finite-range moment exponents, not latent transport parameters.")
    captions={
        'lk_q_scaling':("Moment-order scaling over the fixed 30–100 km interval. Panel (a) shows exponent "
            "zeta(q); panel (b) shows zeta(q)/q, which would be constant under simple scaling. "
            "Solid black curves and shading denote the shared estimate, with U and V retained as grey "
            "diagnostics. The dotted reference is anchored by H=zeta(2)/2 in each displayed component "
            "of the figure. Filled shared markers indicate primary orders 1–3; open markers indicate "
            "high-order sensitivity values 3.5 and 4. The q=2 reference is estimated from the same "
            "observations, and residual intervals use paired resamples. "),
        'lk_q_endpoint_sensitivity':("Sensitivity of shared zeta(q)/q to the fixed separation intervals "
            "30–100, 40–100 and 40–125 km. Points are offset horizontally for clarity. Error bars use "
            "the same whole-storm draws across orders and intervals. The dotted horizontal line is "
            "the primary 30–100 km H=zeta(2)/2 reference. The overlapping intervals are dependent. "),
        'lk_q_structure_functions':("Shared standardised structure functions for q=1 to 4 in steps of 0.5. "
            "Panel (a) shows raw moment amplitudes. Panel (b) rescales each curve by the amplitude A_q "
            "from its 30–100 km power-law fit and takes the q-th root. Under simple scaling these "
            "normalised root curves would share a power-law shape within the fitted interval. "
            "Each order retains its own amplitude; normalisation does not enforce equal slopes. "
            "Curves outside 30–100 km are displayed as context, not additional claimed scaling ranges. ")}
    for stem,caption in captions.items():(figdir/f'{stem}_caption.txt').write_text(caption+common+'\n')
    atomic_json(figdir/'lk_q_sweep_provenance.json',{'analysis_directory':str(out),
        'sha256':{name:hashlib.sha256((out/name).read_bytes()).hexdigest()
                  for name in ('metadata.json','storm_moments.npz','summary.json','bootstrap_exponents.npz')},
        'render_software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})


def save(fig,figdir,stem):
    for extension in ('pdf','png'):fig.savefig(figdir/f'{stem}.{extension}',dpi=400)
