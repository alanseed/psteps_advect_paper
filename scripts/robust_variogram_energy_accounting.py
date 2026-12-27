#!/usr/bin/env python
"""Exact same-denominator tail contribution to the mean ordinary variogram."""
import argparse
from pathlib import Path
import json
import warnings
import numpy as np
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write
from psteps_advect.spatial_structure import EDGES
from report_robust_variograms import mean_cells


def analyse(out):
    c=json.loads((out/'experiment.json').read_text());s=json.loads((out/'summary.json').read_text())
    x=np.full((6,32,6,3,2,2,2,len(EDGES)-1),np.nan)
    ordinary=np.full((6,32,6,3,2,2,len(EDGES)-1),np.nan)
    for job in c['jobs']:
        with np.load(out/'blocks'/(job['block_id']+'.npz')) as z:
            for index,source in enumerate(job['inputs']):
                motions=sorted({(q['beta'],q['amplitude']) for q in job['inputs']});m=motions.index((source['beta'],source['amplitude']))
                loc=(job['environment'],job['block'],m,['slow','median','fast'].index(source['rate']),['transport','evolving'].index(source['condition']))
                full=z['curves'][index,0];fraction=z['tail_energy_fraction'][index]
                contribution=fraction*full[None]
                contribution=np.where((full[None]==0)&np.isnan(fraction),0,contribution)
                ordinary[loc]=full;x[loc]=contribution
                remaining=full[None]-contribution
                np.testing.assert_allclose(contribution+remaining,np.broadcast_to(full,contribution.shape),rtol=1e-12,atol=1e-12,equal_nan=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        numerator=mean_cells(x);denominator=mean_cells(ordinary)
        np.testing.assert_allclose(denominator,np.asarray(s['mean'],float)[:,:,0],rtol=1e-12,atol=1e-12,equal_nan=True)
        untouched=mean_cells(ordinary[...,None,:,:]-x)
        np.testing.assert_allclose(numerator+untouched,np.broadcast_to(denominator[:,:,None],numerator.shape),rtol=1e-12,atol=1e-12,equal_nan=True)
        frac=np.nanmean(numerator,axis=-2)/np.nanmean(denominator,axis=-2)[:,:,None]
        with np.load(out/'bootstrap_curves.npz') as z:draws=z['draws'];original=z['curves'][:,:,:,0].mean(axis=3)
        bootstrap=[]
        for k,draw in enumerate(draws):
            num=mean_cells(x[np.arange(6)[:,None],draw]);bootstrap.append(np.nanmean(num,axis=-2)/original[k,:,:,None])
        bs=np.asarray(bootstrap)
        lower,upper=np.nanquantile(bs,[.025,.975],axis=0)
    band=(EDGES[:-1]>=80)&(EDGES[1:]<=100);rows=[]
    for ri,rate in enumerate(['slow','median','fast']):
        for ci,condition in enumerate(['transport','evolving']):
            for t,tail in enumerate(['largest_1pct','largest_5pct']):
                # Ratio of mean physical contributions across the reference band.
                ratio=float(np.nanmean(numerator[ri,ci,t,:,band])/np.nanmean(denominator[ri,ci,:,band]))
                rows.append(dict(rate=rate,condition=condition,tail=tail,mean_curve_fraction_80_100=ratio))
    write(out/'energy_accounting.json',dict(incident_mean_semivariance=numerator,nonincident_mean_semivariance=untouched,mean_curve_fraction=frac,lower=lower,upper=upper,rows=rows,
        same_denominator_additive_identity_verified=True,ordinary_aggregation_matches_primary_summary=True,
        distinction='Contribution/total after averaging physical semivariance differs from the average of fieldwise contribution fractions. This is exact pair-energy accounting, not independent process covariance.',source_sha256=checksum(__file__)))
    print('Exact mean-curve energy accounting verified',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();analyse(args.output)
