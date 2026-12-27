#!/usr/bin/env python
"""Verify and summarise robust variograms without altering the sealed parent."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import shutil
import warnings

import numpy as np
from scipy.special import ndtri
from psteps_advect.spatial_structure import EDGES
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write


def audit(out):
    c=json.loads((out/'experiment.json').read_text());parent=Path(c['parent'])
    assert checksum(parent/'acceptance_manifest.json')==c['parent_acceptance_sha256']
    state=json.loads((out/'execution.json').read_text());assert checksum(out/'experiment.json')==state['config_sha256']
    for path,h in state['sources'].items():assert checksum(Path(path))==h
    maximum=0.;fields=0;independent=0
    parent_v=json.loads((parent/'verification.json').read_text())
    for e in range(6):
        name=f'{e:02d}_records.json';assert checksum(parent/'verification_parts'/name)==parent_v['parts'][name]
        lookup={r['key']:r for r in json.loads((parent/'verification_parts'/name).read_text()) if r['experiment']=='e5'}
        for job in [j for j in c['jobs'] if j['environment']==e]:
            cp=json.loads((out/'blocks'/(job['block_id']+'.json')).read_text())
            for name,h in cp['files'].items():assert checksum(out/name)==h
            with np.load(out/'blocks'/(job['block_id']+'.npz')) as z:
                assert list(z['keys'])==[s['key'] for s in job['inputs']]
                for index,source in enumerate(job['inputs']):
                    q=lookup[source['key']];a=q['analysis']['populations']['ordinary'];curves=z['curves'][index];counts=z['pair_counts'][index]
                    assert int(z['n'][index])==q['analysis']['n_eligible']
                    if a['supported']:
                        reference=np.asarray(a['curves']['r'],float)
                        np.testing.assert_allclose(curves[0],reference,equal_nan=True,rtol=1e-12,atol=1e-12)
                        np.testing.assert_array_equal(counts,a['pair_counts'])
                        maximum=max(maximum,float(np.nanmax(abs(curves[0]-reference),initial=0)))
                    else:assert np.isnan(curves).all()
                    retained=q['analysis']['populations']['retained95']
                    if retained['supported']:np.testing.assert_allclose(curves[3],np.asarray(retained['curves']['r'],float),equal_nan=True,rtol=1e-12,atol=1e-12)
                    else:assert np.isnan(curves[3]).all()
                    fields+=1
                    if job['block'] not in [0,31] or source['beta']!=2.7 or source['amplitude']!=.75:continue
                    assert checksum(Path(source['path']))==source['sha256']
                    with np.load(source['path']) as original:
                        use=original['gaussian8_eligible'];xy=original['xy'][use];r=original['velocity_m_s'][use]-original['predictions'][3,use]
                    # Separate explicit pair loop, independent of production geometry/helper.
                    pairs=[[] for _ in range(len(EDGES)-1)];top=[]
                    for f in [.01,.05]:
                        rank=sorted(range(len(r)),key=lambda i:(float(np.linalg.norm(r[i])),i));k=int(np.ceil(f*len(r)));top.append(set(rank[len(r)-k:]) if k else set())
                    for i in range(len(r)):
                        for j in range(i+1,len(r)):
                            distance=float(np.hypot(*(xy[i]-xy[j])))
                            if 0<distance<=125:
                                b=min(int(np.searchsorted(EDGES,distance,side='right')-1),len(EDGES)-2);pairs[b].append((i,j))
                    for b,ij in enumerate(pairs):
                        assert counts[b]==len(ij)
                        if len(ij)<30 or len(r)<20:continue
                        d=np.array([r[j]-r[i] for i,j in ij]);n=len(d)
                        ch=(np.sum(np.abs(d)**.5,axis=0)/n)**4/(2*(.457+.494/n+.045/n**2))
                        med=np.array([sorted(np.abs(d[:,component])) for component in range(2)])
                        m=np.array([(a[(n-1)//2]+a[n//2])/2 for a in med]);median=m*m/(2*ndtri(.75)**2)
                        np.testing.assert_allclose(curves[1,:,b],ch,rtol=1e-12,atol=1e-12)
                        np.testing.assert_allclose(curves[2,:,b],median,rtol=1e-12,atol=1e-12)
                        for t,selected in enumerate(top):
                            touched=np.array([i in selected or j in selected for i,j in ij]);fraction=np.sum(d[touched]**2,axis=0)/np.sum(d*d,axis=0)
                            np.testing.assert_allclose(z['tail_energy_fraction'][index,t,:,b],fraction,rtol=1e-12,atol=1e-12)
                            np.testing.assert_allclose(z['tail_pair_fraction'][index,t,b],touched.mean(),rtol=1e-12,atol=1e-12)
                    independent+=1
    assert fields==6912
    result=dict(passed=True,pairs=fields,all_ordinary_and_retained_curves_match_audited_parent=True,
        maximum_parent_curve_difference=maximum,independent_pair_loop_fields=independent,
        independent_ch_median_and_influence_checks=True,parent_acceptance_unchanged=True,source_sha256=checksum(__file__))
    write(out/'verification.json',result);print(json.dumps(result,indent=2),flush=True)


def mean_cells(a):
    return np.nanmean(np.nanmean(a,axis=1),axis=(0,1))


def fit_line(values):
    x=(EDGES[:-1]+EDGES[1:])/2;mask=(EDGES[:-1]>=20)&(EDGES[1:]<=100)&np.isfinite(values)
    if mask.sum()<6:return dict(bins=int(mask.sum()),intercept=None,slope=None,r2=None)
    xx=np.column_stack([np.ones(mask.sum()),x[mask]]);y=values[mask];coef=np.linalg.lstsq(xx,y,rcond=None)[0];error=np.sum((y-xx@coef)**2);total=np.sum((y-y.mean())**2)
    return dict(bins=int(mask.sum()),intercept=float(coef[0]),slope=float(coef[1]),r2=float(1-error/total) if total>0 else None)


def summarise(out):
    c=json.loads((out/'experiment.json').read_text());assert json.loads((out/'verification.json').read_text())['passed']
    rates=['slow','median','fast'];conditions=['transport','evolving'];shape=(6,32,6,3,2)
    curves=np.full(shape+(4,2,len(EDGES)-1),np.nan);energy=np.full(shape+(2,2,len(EDGES)-1),np.nan);fractions=np.full(shape+(2,len(EDGES)-1),np.nan)
    n=np.zeros(shape,int);counts=np.zeros(shape+(len(EDGES)-1,),int);removed=np.zeros(shape+(2,),int)
    for job in c['jobs']:
        with np.load(out/'blocks'/(job['block_id']+'.npz')) as z:
            for index,s in enumerate(job['inputs']):
                motion=sorted({(x['beta'],x['amplitude']) for x in job['inputs']}).index((s['beta'],s['amplitude']))
                location=(job['environment'],job['block'],motion,rates.index(s['rate']),conditions.index(s['condition']))
                curves[location]=z['curves'][index];energy[location]=z['tail_energy_fraction'][index];fractions[location]=z['tail_pair_fraction'][index]
                n[location]=z['n'][index];counts[location]=z['pair_counts'][index];removed[location]=z['removed_counts'][index]
    # Same-field support over the complete 20-100 km shape diagnostic range.
    selected=(EDGES[:-1]>=20)&(EDGES[1:]<=100)
    fixed=np.isfinite(curves[...,0,0,selected]).all(axis=-1)
    fixed_curves=np.where(fixed[...,None,None,None],curves,np.nan)
    rng=np.random.default_rng(2026120108);draws=rng.integers(0,32,(1000,6,32));boots=[];eboots=[];pboots=[];fixed_boots=[]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        mean=mean_cells(curves);emean=mean_cells(energy);pmean=mean_cells(fractions);fixed_mean=mean_cells(fixed_curves)
        median_field=np.nanmean(np.nanmedian(curves,axis=1),axis=(0,1))
        for draw in draws:
            index=np.arange(6)[:,None]
            boots.append(mean_cells(curves[index,draw]));eboots.append(mean_cells(energy[index,draw]));pboots.append(mean_cells(fractions[index,draw]));fixed_boots.append(mean_cells(fixed_curves[index,draw]))
        boot=np.asarray(boots);eboot=np.asarray(eboots);pboot=np.asarray(pboots);fboot=np.asarray(fixed_boots)
        write(out/'summary.json',dict(methods=c['methods'],rates=rates,conditions=conditions,lag_edges_km=EDGES,mean=mean,lower=np.nanquantile(boot,.025,axis=0),upper=np.nanquantile(boot,.975,axis=0),
            median_field_summary=median_field,tail_energy_mean=emean,tail_energy_lower=np.nanquantile(eboot,.025,axis=0),tail_energy_upper=np.nanquantile(eboot,.975,axis=0),
            tail_pair_mean=pmean,tail_pair_lower=np.nanquantile(pboot,.025,axis=0),tail_pair_upper=np.nanquantile(pboot,.975,axis=0),
            supported_fields=np.isfinite(curves).sum(axis=(0,1,2)),supported_cells=(np.isfinite(curves).sum(axis=1)>0).sum(axis=(0,1)),
            fixed_cohort_mean=fixed_mean,fixed_cohort_lower=np.nanquantile(fboot,.025,axis=0),fixed_cohort_upper=np.nanquantile(fboot,.975,axis=0),
            fixed_cohort_fields=fixed.sum(axis=(0,1,2)),fixed_cohort_cells=(fixed.sum(axis=1)>0).sum(axis=(0,1)),
            physical_component_units='m2/s2',weighting='Equal fields per environment/motion cell, then supported cells equally per lag; 1000 paired stratified block resamples, preserving missing bins. U/V not pooled before estimation.',
            bounds='Robust curves estimate central increment scale under Gaussian calibration, not the unconditional heavy-tail covariance. Retained95 and fixed cohorts are distinct support sensitivities.'))
        np.savez_compressed(out/'bootstrap_curves.npz',curves=boot,fixed_curves=fboot,energy=eboot,pair_fraction=pboot,draws=draws)
    rows=[];band=(EDGES[:-1]>=80)&(EDGES[1:]<=100)
    for ri,rate in enumerate(rates):
        for ci,condition in enumerate(conditions):
            for mi,method in enumerate(c['methods']):
                curve=np.nanmean(mean[ri,ci,mi],axis=0);bs=np.nanmean(boot[:,ri,ci,mi],axis=1)
                ref=np.nanmean(curve[band]);reference_bs=np.nanmean(bs[:,band],axis=1)
                fit=fit_line(curve);slope_boot=[fit_line(a)['slope'] for a in bs];slope_boot=np.array([x for x in slope_boot if x is not None])
                rows.append(dict(rate=rate,condition=condition,method=method,reference_80_100_km=float(ref),reference95=np.nanquantile(reference_bs,[.025,.975]),
                    linear_fit=fit,slope95=np.quantile(slope_boot,[.025,.975]) if len(slope_boot) else None,
                    fixed_cohort_fit=fit_line(np.nanmean(fixed_mean[ri,ci,mi],axis=0))))
    influence=[]
    for ri,rate in enumerate(rates):
        for ci,condition in enumerate(conditions):
            for t,label in enumerate(['largest_1pct','largest_5pct']):
                influence.append(dict(rate=rate,condition=condition,tail=label,energy_fraction_80_100=float(np.nanmean(emean[ri,ci,t,:,band])),
                    pair_fraction_80_100=float(np.nanmean(pmean[ri,ci,t,band])),
                    actual_removed_fraction_mean=float(np.mean(removed[:,:,:,ri,ci,t]/np.maximum(n[:,:,:,ri,ci],1))),
                    pooled_field_bin_fraction_majority_touched=float(np.nanmean(np.where(np.isfinite(fractions[:,:,:,ri,ci,t,band]),fractions[:,:,:,ri,ci,t,band]>.5,np.nan)))))
    write(out/'diagnostics.json',dict(curve_rows=rows,influence=influence))
    print('Summaries and paired uncertainty complete',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['audit','summarise']);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    if args.action=='audit':audit(args.output)
    else:summarise(args.output)
