"""Render an audited fixed-Gaussian8 evolution comparison without refitting."""
import argparse
import json
from pathlib import Path

import numpy as np
from .cases_io import atomic_json
from .e2_sources import checksum
from .e5_evolution import validate


def render(output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    output=Path(output);c=validate(output)
    if not json.loads((output/'verification.json').read_text())['passed']:
        raise ValueError('Numerical audit must pass')
    s=json.loads((output/'summary.json').read_text())
    environments=sorted({r['environment'] for r in s['conditions']})
    ncols=min(3,len(environments));nrows=(len(environments)+ncols-1)//ncols
    fig,axes=plt.subplots(nrows,ncols,figsize=(3.6*ncols,3.6*nrows),
                          squeeze=False,layout='constrained')
    rates=['slow','median','fast']
    for ax,e in zip(axes.flat,environments):
        for beta,shade in [(2.3,'.1'),(2.7,'.4'),(3.1,'.7')]:
            for amplitude,style in [(.75,'-'),(1.5,'--')]:
                rows=[next(r for r in s['conditions'] if r['environment']==e and r['beta']==beta and
                           r['amplitude']==amplitude and r['rate']==rate) for rate in rates]
                values=[r['residual_mse_increase_m2_s2']['mean'] for r in rows]
                ax.plot(range(3),[np.nan if v is None else v for v in values],style,color=shade,
                        marker='o',ms=3,label=f'β {beta:g}, SD × {amplitude:g}')
        ax.axhline(0,color='.65',lw=.5)
        ax.set(xticks=range(3),xticklabels=[r.capitalize() for r in rates],
               xlabel='Prescribed evolution rate',title=f'Environment {e}')
    axes[0,0].set_ylabel('Evolved − transport residual MSE ((m/s)²)')
    axes.flat[-1].legend(fontsize=6)
    fig.suptitle(f'E5 {c["stage"]}: fixed Gaussian8; 12 burn-in updates; 250-km domain')
    folder=output/'figures';folder.mkdir(exist_ok=True)
    fig.savefig(folder/'evolution_residual_increase.pdf')
    fig.savefig(folder/'evolution_residual_increase.png',dpi=400)
    plt.close(fig)
    caption=('Paired last-step evolved minus own post-burn-in transport control, '
             'averaging component MSE within field and supported independent blocks within condition. '
             'Fixed Gaussian8/unit gain; original accepted populations may differ. '
             'Exact-location sensitivity, support counts and block-bootstrap intervals are in pair records/summary. '
             f'{len(c["jobs"])//len(environments)} independent blocks per environment; no width or residual-independence claim.\n')
    (folder/'evolution_residual_increase_caption.txt').write_text(caption)
    atomic_json(folder/'provenance.json',dict(summary_sha256=checksum(output/'summary.json'),
        verification_sha256=checksum(output/'verification.json'),plot_source_sha256=checksum(__file__)))
    # Show all accepted-population field scores; logarithmic display retains tails.
    records=[json.loads(path.read_text()) for path in (output/'pairs').glob('*.json')]
    ncols=min(3,len(environments));nrows=(len(environments)+ncols-1)//ncols
    fig,axes=plt.subplots(nrows,ncols,figsize=(3.6*ncols,3.6*nrows),
                          squeeze=False,layout='constrained',sharey=True)
    jitter=np.random.default_rng(2026112607)
    for ax,e in zip(axes.flat,environments):
        for condition,offset,marker in [('transport',-.13,'o'),('evolving',.13,'s')]:
            medians=[]
            for i,rate in enumerate(rates):
                group=[r for r in records if r['job']['environment']==e and r['rate']==rate and
                       r['condition']==condition and r['fixed_gaussian8']['status']=='scorable']
                loss=np.array([np.mean(r['fixed_gaussian8']['budget']['mse_r']) for r in group])
                ax.scatter(i+offset+jitter.uniform(-.07,.07,len(loss)),loss,s=12,marker=marker,
                    facecolors='none' if condition=='transport' else '.4',edgecolors='.4',linewidths=.5,
                    label=condition.capitalize() if i==0 else None)
                medians.append(np.median(loss) if len(loss) else np.nan)
            ax.plot(np.arange(3)+offset,medians,'--' if condition=='transport' else '-',color='black',lw=1.)
        ax.set(yscale='log',xticks=range(3),xticklabels=[r.capitalize() for r in rates],
               xlabel='Prescribed evolution rate',title=f'Environment {e}')
    axes[0,0].set_ylabel('Field residual MSE ((m/s)²), log scale')
    axes.flat[-1].legend(fontsize=7)
    fig.suptitle(f'E5 {c["stage"]}: all supported fields; lines show medians')
    fig.savefig(folder/'evolution_field_residuals.pdf')
    fig.savefig(folder/'evolution_field_residuals.png',dpi=400)
    plt.close(fig)
    (folder/'evolution_field_residuals_caption.txt').write_text(
        'All Gaussian8-scorable field-level residual MSE values, averaged over U/V, '
        'with medians by condition and rate. Each panel pools paired beta/amplitude conditions for display; '
        'these dots are not independent replicates. No scores are trimmed. Log scale exposes accepted LK tails.\n')
    atomic_json(folder/'provenance.json',dict(summary_sha256=checksum(output/'summary.json'),
        verification_sha256=checksum(output/'verification.json'),plot_source_sha256=checksum(__file__)))
    return str(folder)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    print(render(p.parse_args().output))
