#!/usr/bin/env python3
"""Separate between-member curve variability, paired error variance and bias.

This supplements, without modifying, the frozen simulation/primary analysis.
Variance of the sampled or LK curve need not increase: retain correlations with
full-grid structure as well as the sampling/tracking cross contribution.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import shutil
import numpy as np
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.lk_variograms import clean
from psteps_advect.lk_sampling_attribution import ARCHIVE
from psteps_advect.spatial_structure import EDGES


def paired_variance(curves):
    """Input member x [D,T,L] x lag. Require common finite member support."""
    curves=np.asarray(curves,float)
    nb=curves.shape[-1];counts=np.zeros(nb,int)
    covariance=np.full((nb,3,3),np.nan);means=np.full((3,nb),np.nan)
    observed_sd=np.full((3,nb),np.nan)
    for b in range(nb):
        values=curves[:,:,b];values=values[np.isfinite(values).all(1)]
        counts[b]=len(values)
        if len(values)<2:continue
        d,t,l=values.T;parts=np.column_stack([d,t-d,l-t])
        covariance[b]=np.cov(parts,rowvar=False,ddof=1)
        means[:,b]=parts.mean(0);observed_sd[:,b]=values.std(0,ddof=1)
    # Var(T)=Var(D+A); Var(L)=Var(D+A+B). Cross covariances are signed.
    recovered_sampling=np.sum(covariance[:,:2,:2],axis=(1,2))
    recovered_total=np.sum(covariance,axis=(1,2))
    residual=max(float(np.nanmax(abs(recovered_sampling-observed_sd[1]**2))),
                 float(np.nanmax(abs(recovered_total-observed_sd[2]**2))))
    return dict(count=counts,means_D_A_B=means,covariance_D_A_B=covariance,
                observed_sd_D_T_L=observed_sd,max_variance_identity_error=residual)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE);args=p.parse_args()
    archive=args.archive;ensure_writable(archive);config=json.loads((archive/'experiment.json').read_text());results={}
    with np.load(archive/'paired_curves.npz',allow_pickle=False) as cache:
        for key in cache.files:
            # Average components first; never treat U and V as member replicates.
            values=cache[key].mean(2);d,t,l=values[:,0],values[:,2],values[:,3]
            statistics=paired_variance(np.stack([d,t,l],axis=1));statistics['scale_ranges']={}
            for lo,hi in [(5,30),(30,100)]:
                b=(EDGES[:-1]>=lo)&(EDGES[1:]<=hi);valid=np.isfinite(d[:,b])&np.isfinite(t[:,b])&np.isfinite(l[:,b])
                relative=np.array([np.where(valid,(t[:,b]-d[:,b])/d[:,b],np.nan),
                                   np.where(valid,(l[:,b]-t[:,b])/d[:,b],np.nan)])
                sd=statistics['observed_sd_D_T_L'][:,b]
                cov=statistics['covariance_D_A_B'][b]
                statistics['scale_ranges'][f'{lo}-{hi}']=dict(
                    rms_between_member_sd_D_T_L=np.sqrt(np.nanmean(sd**2,axis=1)),
                    mean_relative_bias_A_B=np.nanmean(relative,axis=(1,2)),
                    rms_relative_sd_A_B=np.sqrt(np.nanmean(np.nanvar(relative,axis=1,ddof=1),axis=1)),
                    mean_variance_D_A_B=np.nanmean(np.diagonal(cov,axis1=1,axis2=2),axis=0),
                    mean_twice_covariance_DA_DB_AB=2*np.nanmean(cov[:,[0,0,1],[1,2,2]],axis=0))
            results[key]=statistics
    source=Path(__file__)
    atomic_json(archive/'uncertainty_summary.json',clean(dict(results=results,
        members_per_beta=config['members'],independent_member_blocks=config['members'],
        paired_curves_sha256=sha256((archive/'paired_curves.npz').read_bytes()).hexdigest(),
        script_sha256=sha256(source.read_bytes()).hexdigest())))
    shutil.copy2(source,archive/'source'/source.name)
    maximum=max(x['max_variance_identity_error'] for x in results.values())
    if maximum>1e-10:raise ValueError('Variance attribution identity failed')
    print(f'Paired variance decomposition verified: maximum absolute error {maximum:.3g}')

if __name__=='__main__':main()
