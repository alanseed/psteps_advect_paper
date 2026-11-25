#!/usr/bin/env python3
"""Publication views retaining both typical structure and rare large failures.

All members remain in numerical summaries; median views complement means.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.lk_sampling_attribution import ARCHIVE,ROOT
from psteps_advect.cases_io import atomic_json
from psteps_advect.lk_variograms import clean
from psteps_advect.spatial_structure import EDGES


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,default=ARCHIVE);args=parser.parse_args()
    out=args.archive;summary=json.loads((out/'summary.json').read_text());c=summary['config'];groups={};reports={};hashes={}
    for beta in c['betas']:
        data=[];own=[];records=[]
        for member in range(c['members']):
            p=out/'members'/f'b{beta:.1f}_m{member:03d}.npz';r=json.loads(p.with_suffix('.json').read_text())
            if sha256(p.read_bytes()).hexdigest()!=r['sha256']:raise ValueError('Checkpoint changed')
            hashes[p.name]=r['sha256'];records.append(r)
            with np.load(p) as z:data.append(z['curves']);own.append(z['own_curves'])
        groups[beta]=(np.array(data).mean(3),np.array(own).mean(3));reports[beta]=records
    h=(EDGES[:-1]+EDGES[1:])/2;use=(EDGES[:-1]>=5)&(EDGES[1:]<=100);display=use
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    provenance=dict(archive=str(out),summary_sha256=sha256((out/'summary.json').read_bytes()).hexdigest(),
        analysis_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),members=hashes,
        presentation='Median curves and median/mean paired ratios;10-90percentile ranges; every member retained in full mean-square and variance summaries.')
    def save(fig,name):
        for ext in ['pdf','png']:fig.savefig(ROOT/'figs'/f'{name}.{ext}',dpi=400)
        plt.close(fig);atomic_json(ROOT/'figs'/f'{name}_provenance.json',provenance)
    fig,axes=plt.subplots(3,2,figsize=(7.2,7.6),sharex=True,layout='constrained')
    data,_=groups[2.7]
    for ci,condition in enumerate(c['conditions']):
        a=data[:,ci];d,r,t,l=a[:,:4].transpose(1,0,2)
        for values,ls,color,label in zip([d,r,t,l],['-',':','--','-.'],['black','.5','.35','black'],['Full grid','Uniform support','LK support: truth','LK estimates']):
            axes[0,ci].loglog(h[display],np.nanmedian(values[:,display],axis=0),ls=ls,color=color,label=label)
        for v,ls,color,label in [(t/d,'--','.4','Sampling'),(l/d,'-','black','Sampling + LK')]:
            q=np.nanquantile(v[:,display],[.1,.5,.9],axis=0)
            axes[1,ci].loglog(h[display],q[1],ls=ls,color=color,label=label+' median')
            axes[1,ci].loglog(h[display],np.nanmean(v[:,display],axis=0),ls=':',color=color,lw=.8,label=label+' mean')
            axes[1,ci].fill_between(h[display],q[0],q[2],color=color,alpha=.12)
        axes[1,ci].axhline(1,color='.6',lw=.6)
        terms=np.array(summary['results'][f'b2.7_{condition}']['mse_terms'],dtype=float)
        for v,ls,color,label in zip(terms,['--',':','-.','-'],['.4','.2','.6','black'],['Sampling','LK increment','Cross term','Total']):
            axes[2,ci].semilogx(h[display],v[display],ls=ls,color=color,label=label)
        axes[2,ci].axhline(0,color='.6',lw=.6);axes[0,ci].set_title(['Transport only','With rainfall evolution'][ci])
        axes[2,ci].set_xlabel('Separation (km)')
        for ax in axes[:,ci]:ax.set_xlim(5,100);ax.grid(alpha=.15)
    for i,label in enumerate(['Median standardised $S_2(h)$','Ratio to full-grid truth','Mean squared curve error']):axes[i,0].set_ylabel(label)
    for i in range(2):axes[i,0].legend(frameon=False,fontsize=6.5)
    axes[2,1].legend(frameon=False,fontsize=6.5,loc='upper left')
    save(fig,'lk_sampling_attribution')
    fig,axes=plt.subplots(2,3,figsize=(9,5.6),sharex=True,layout='constrained')
    for bi,beta in enumerate(c['betas']):
        data,own=groups[beta]
        for ci,condition in enumerate(c['conditions']):
            a=data[:,ci];d=a[:,0];t=a[:,2];l=a[:,3];ax=axes[ci,bi]
            ratios=[t/d,l/d,own[:,ci,0]/d,own[:,ci,1]/d]
            for v,ls,color,label in zip(ratios,['--','-',':','-.'],['.4','black','.4','black'],['Sampling','Sampling + LK','Sampling: own SD','LK: own SD']):
                ax.loglog(h[display],np.nanmedian(v[:,display],axis=0),ls=ls,color=color,label=label)
            ax.axhline(1,color='.6',lw=.6);ax.set_xlim(5,100);ax.grid(alpha=.15)
            if ci==0:ax.set_title(r'$\beta=$'+str(beta))
            else:ax.set_xlabel('Separation (km)')
    axes[0,0].set_ylabel('Transport: median ratio');axes[1,0].set_ylabel('Evolution: median ratio');axes[0,0].legend(frameon=False,fontsize=6.5)
    save(fig,'lk_sampling_sensitivity')
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.4),sharey=True,layout='constrained');errors={}
    for ci,condition in enumerate(c['conditions']):
        ax=axes[ci]
        for bi,beta in enumerate(c['betas']):
            data,_=groups[beta];a=data[:,ci];d=a[:,0];t=a[:,2];l=a[:,3]
            for values,offset,shade,label in [(t,-.14,'.55','Sampling'),(l,.14,'black','Sampling + LK')]:
                error=np.sqrt(np.nanmean(np.log(values[:,use]/d[:,use])**2,axis=1));position=bi+offset
                ax.boxplot([error],positions=[position],widths=.2,whis=(10,90),showfliers=False,patch_artist=True,
                    boxprops=dict(facecolor='white',edgecolor=shade),medianprops=dict(color=shade),
                    whiskerprops=dict(color=shade),capprops=dict(color=shade))
                jitter=np.linspace(-.06,.06,len(error));ax.scatter(position+jitter,error,s=7,c=shade,alpha=.65,label=label if bi==0 else None,zorder=3)
                errors[f'b{beta:.1f}_{condition}_{label}']=error
        ax.set_xticks(range(3),[str(b) for b in c['betas']]);ax.set_xlabel(r'Input $\beta$');ax.set_yscale('log');ax.grid(axis='y',alpha=.15)
        ax.set_title(['Transport only','With rainfall evolution'][ci])
    axes[0].set_ylabel('Per-member log-space RMSE');axes[0].legend(frameon=False,fontsize=7)
    save(fig,'lk_sampling_error_distribution')
    atomic_json(out/'member_error_distributions.json',clean(dict(log_rmse=errors,tracking=reports)))
    shutil.copy2(Path(__file__),out/'source'/Path(__file__).name)
    print('Median/mean attribution, normalisation sensitivity and full error-distribution figures written.')

if __name__=='__main__':main()
