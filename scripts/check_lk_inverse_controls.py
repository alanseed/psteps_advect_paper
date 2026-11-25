#!/usr/bin/env python
"""Diagnose held-out recovery using saved truth, without new simulations."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from psteps_advect.lk_inverse import ROOT
from psteps_advect.lk_inverse import ARCHIVE, jobs, job_key, fit_curve, ensemble_mean
from psteps_advect.synthetic_lk import dense_structure
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.lk_variograms import clean


def main():
    p=ARCHIVE;ensure_writable(p);c=json.loads((p/'experiment.json').read_text());summary=json.loads((p/'summary.json').read_text())
    groups=defaultdict(list);dense_cache={};hashes={};keys=[];arrays=[]
    for job in jobs(c):
        key=job_key(job);file=p/'trials'/f'{key}.npz';meta=json.loads(file.with_suffix('.json').read_text())
        assert sha256(file.read_bytes()).hexdigest()==meta['sha256'];hashes[key]=meta['sha256']
        cache_key=job['stage'],job['beta'],job['member']
        with np.load(file,allow_pickle=False) as z:
            field=z['prescribed_velocity'];fingerprint=sha256(field.tobytes()).hexdigest()
            if cache_key not in dense_cache:dense_cache[cache_key]=(fingerprint,dense_structure(field.astype(float))[0])
            else:assert dense_cache[cache_key][0]==fingerprint, 'Prescribed motion changed across temporal conditions'
            curves={'full_grid_prescribed':dense_cache[cache_key][1],
                    'sampled_transport':z['sampled_truth_s2'].copy(),'lk':z['s2'].copy()}
            for kind,curve in curves.items():
                groups[kind,job['stage'],job['stratum'],job['beta']].append(curve)
                keys.append([kind,key]);arrays.append(curve)
    results=[]
    for kind in ['full_grid_prescribed','sampled_transport','lk']:
        for label in c['chi30_targets']:
            forward=np.array([ensemble_mean(groups[kind,'calibration',label,b],c['minimum_supported_members'])[0] for b in c['beta_grid']])
            cases=[]
            for beta in c['validation_betas']:
                target,_=ensemble_mean(groups[kind,'validation',label,beta],1)
                fit=fit_curve(c['beta_grid'],forward,target)
                if kind=='lk':
                    old=next(r for r in summary['validation'] if r['stratum']==label and r['true_beta']==beta)
                    assert abs(old['ensemble_fit']['beta']-fit['beta'])<1e-12
                cases.append(dict(true_beta=beta,estimate=fit['beta'],error=fit['beta']-beta,boundary=fit['boundary']))
            error=np.array([r['error'] for r in cases])
            results.append(dict(control=kind,stratum=label,cases=cases,mae=float(np.mean(abs(error))),bias=float(error.mean())))
    atomic_json(p/'truth_control_recovery.json',clean(dict(results=results,unique_prescribed_fields=len(dense_cache),
        source_trial_hashes=hashes,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        interpretation='Same finite crop, standardisation, seeds and inverse objective; prescribed full-grid control removes transport, LK and conditional feature sampling. Sampled-transport control retains numerical transport and LK-conditioned locations, without fitted LK vectors. Full-grid controls repeat identical fields across temporal strata and are not independent replications.')))
    np.savez_compressed(p/'truth_control_curves.npz',keys=np.array(keys),curves=np.array(arrays))
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,3,figsize=(7.1,3.1),sharex=True,sharey=True,layout='constrained')
    settings=[('full_grid_prescribed',':','s','.35','Prescribed, full grid'),
              ('sampled_transport','--','^','.5','Transport at LK locations'),('lk','-','o','black','LK estimates')]
    for ax,(label,chi) in zip(axes,c['chi30_targets'].items()):
        ax.plot([2.2,3.4],[2.2,3.4],ls='--',color='.75',lw=.7,label='Identity')
        for kind,style,marker,colour,title in settings:
            rows=next(r['cases'] for r in results if r['control']==kind and r['stratum']==label)
            ax.plot([r['true_beta'] for r in rows],[r['estimate'] for r in rows],ls=style,marker=marker,color=colour,ms=3,label=title)
        ax.set_title(r'$\chi_{30}=$'+f'{chi:.3f}');ax.set_xlabel(r'Prescribed $\beta$')
        ax.set_xlim(2.15,3.45);ax.set_ylim(2.15,3.45);ax.set_xticks([2.3,2.7,3.1]);ax.set_yticks([2.2,2.6,3.,3.4]);ax.grid(alpha=.15)
    axes[0].set_ylabel(r'Recovered $\beta$');handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,frameon=False,fontsize=7,ncol=2,loc='outside upper center')
    name=ROOT/'figs/lk_inverse_q2_truth_controls'
    for ext in ['pdf','png']:fig.savefig(str(name)+'.'+ext,dpi=400)
    plt.close(fig)
    Path(str(name)+'_caption.txt').write_text(
        'Held-out inverse recovery controls calculated from the existing 162 synthetic pairs without new generation. Each curve applies the same input-beta grid, per-component finite-field standardisation, equal-bin log discrepancy over 5–100 km, six calibration members and four independent validation members per condition. Square dotted: all grid-point pairs of the prescribed velocity on the 250 km crop, removing transport, feature sampling and LK estimation. Triangle dashed: effective numerical transport vectors at the accepted LK source locations, retaining transport and conditional feature sampling but replacing the fitted LK values. Circle solid: the actual accepted LK estimates. The grey diagonal is exact recovery. Validation inputs 2.3, 2.7 and 3.1 are absent from the calibration grid. Prescribed fields and member seeds are identical across temporal conditions, verified by array hashes; the repeated full-grid control in the three panels is the same reference, not independent evidence. Nonconverged transport-map references use the archived validity flags. Finite-crop/standardisation/ensemble effects already produce imperfect recovery before tracking; LK adds further departures, particularly under stronger evolution. The error contributions cannot be decomposed by subtracting the resulting mean absolute errors. The results do not establish structural non-identifiability or an observed wind spectrum.\n')
    atomic_json(Path(str(name)+'_provenance.json'),dict(archive=str(p),script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        controls_sha256=sha256((p/'truth_control_recovery.json').read_bytes()).hexdigest()))
    for r in results:print(r['control'],r['stratum'],'MAE',round(r['mae'],4),'estimates',[round(x['estimate'],4) for x in r['cases']])

if __name__=='__main__':main()
