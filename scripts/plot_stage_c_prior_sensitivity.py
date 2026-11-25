#!/usr/bin/env python3
"""Supplement Stage C figures from saved results, without new simulations."""
import argparse
import json
from pathlib import Path
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.provenance import ROOT,ensure_writable
from psteps_advect.transport_inverse import checksum
from psteps_advect.cases_io import atomic_json
from psteps_advect.response_filters import FIT_BINS


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,default=Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_response/stage_c_gaussian_v1')
    archive=parser.parse_args().archive
    ensure_writable(archive)
    summary=json.loads((archive/'summary.json').read_text());rows=json.loads((archive/'conditional_results.json').read_text())
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(1,2,figsize=(7.1,3.3));derived=[];rng=np.random.default_rng(2026112409)
    for method,color,marker,label in [('fixed_correlated','0.1','o','Fixed beta 2.7'),('matched_reference','0.55','s','Matched beta')]:
        covers=[];intervals=[];spatial=[];spatial_intervals=[]
        for beta in (2.3,2.7,3.1):
            s=next(r for r in summary['conditional'] if r['beta']==beta and r['scenario']=='correlated' and r['method']==method)
            selected=[r for r in rows if r['beta']==beta and r['scenario']=='correlated' and r['true_sigma']==8]
            values=np.array([np.nanmean(np.array(r['methods'][method]['gamma_coverage'],float)[:,FIT_BINS]) for r in selected])
            draw=rng.integers(0,len(values),size=(1000,len(values)))
            ci=np.percentile(np.mean(values[draw],axis=1),[2.5,97.5])
            covers.append(s['coverage95']['mean']);intervals.append(s['coverage95']['bootstrap95']);spatial.append(np.mean(values));spatial_intervals.append(ci)
            derived.append(dict(method=method,beta=beta,spatial_mean=float(np.mean(values)),spatial_bootstrap95=ci.tolist()))
        for ax,values,ci in zip(axs,(covers,spatial),(intervals,spatial_intervals)):
            values=np.array(values);ci=np.array(ci)
            ax.errorbar([2.3,2.7,3.1],values,yerr=np.maximum(np.stack([values-ci[:,0],ci[:,1]-values]),0),color=color,marker=marker,ls='--' if method=='matched_reference' else '-',capsize=3,label=label)
            ax.set_xlabel('True beta');ax.set_xticks([2.3,2.7,3.1])
    axs[0].axhline(.95,color='0.7',ls=':');axs[1].axhline(29/33,color='0.7',ls=':')
    axs[0].set_ylabel('95% marginal coverage');axs[1].set_ylabel('Structure-function interval coverage');axs[1].set_ylim(0,1.05)
    axs[0].legend(frameon=False,fontsize=8);fig.tight_layout()
    folder=ROOT/'figs';name='lk_stage_c_prior_sensitivity'
    for ext in ('pdf','png'):fig.savefig(folder/f'{name}.{ext}',dpi=400,bbox_inches='tight')
    plt.close(fig)
    (folder/f'{name}_caption.txt').write_text('Latent-prior sensitivity for true sigma=8 km and ordinary correlated residuals. Both candidates use the same fixed Gaussian8 observation response and known mean/ensemble variance; the fixed method assumes latent beta=2.7 while the matched reference uses the generating beta. Left: 95% marginal interval coverage. Right: q=2 spatial rank-interval coverage averaged over 5–100 km bins; the second through second-last of 32 conditional draws has expected coverage 29/33=87.9%. Points average 27 independent eligible test fields after combining U/V and within-field probes or bins; bars bootstrap member fields, not vectors/pairs/bins. The matched reference has an information advantage and is a controlled numerical benchmark, not an application-time parameter estimator. Conservative marginal intervals can coexist with miscalibrated spatial structure.\n')
    note='The predeclared member-5 contamination-scenario example happened to contain zero injected tail vectors. Its observations therefore equal the ordinary correlated case; the repeated mean panels are intentional, not a selected demonstration of robust improvement. Aggregate contamination diagnostics use all eligible test cases.'
    caption=folder/'lk_stage_c_conditional_maps_caption.txt'
    text=caption.read_text()
    if note not in text:caption.write_text(text.rstrip()+' '+note+'\n')
    atomic_json(archive/'prior_sensitivity_supplement.json',dict(rows=derived,caption_note=note))
    atomic_json(folder/f'{name}_provenance.json',dict(archive=str(archive),summary_sha256=checksum(archive/'summary.json'),plotter_sha256=checksum(Path(__file__)),conditional_results_sha256=checksum(archive/'conditional_results.json')))
    shutil.copy2(__file__,archive/'source'/Path(__file__).name)
    verification=json.loads((archive/'verification.json').read_text())
    verification['figure_hashes']={str(q):checksum(q) for q in folder.glob('lk_stage_c_*') if q.is_file()}
    verification['reporting_source_sha256']=checksum(Path(__file__))
    atomic_json(archive/'verification.json',verification)


if __name__=='__main__':main()
