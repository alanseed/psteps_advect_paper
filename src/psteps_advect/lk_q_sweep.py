"""Paired multi-order structure functions of sparse apparent rainfall motion."""
from .provenance import ensure_writable
import argparse
from collections import Counter
import hashlib
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from pysteps_param import get_db

from .cases_io import atomic_json
from .cases_io import ResearchStore, digest
from .lk_variograms import clean
from .lk_scaling import SOURCE, FIGS, distance_matrix, fit_power
from .spatial_structure import EDGES, FINE_MID, ratio_curves

Q=np.arange(1.,4.01,.5)
WINDOWS=((30,100),(40,100),(40,125))
SEED=20261127  # Same whole-storm draws as the preceding q=2 analysis.
ROOT=Path.home()/"data/alan/psteps_advect_data/runs/paper/lk_q_sweep"


def increment_moments(increments,bins,counts,orders=Q):
    """Same pairs and eligibility for every q, including zero increments."""
    increments=np.asarray(increments,float)
    if np.any(increments<0) or not np.isfinite(increments).all():
        raise ValueError('Finite absolute increments required')
    if np.any(np.asarray(orders)<=0):raise ValueError('Positive orders required')
    nbin=len(counts);moments=np.full((len(orders),nbin),np.nan)
    max_share=np.full_like(moments,np.nan)
    good=np.asarray(counts)>=30
    maximum_increment=np.zeros(nbin)
    np.maximum.at(maximum_increment,bins,increments)
    for qi,q in enumerate(orders):
        power=increments**q
        total=np.bincount(bins,weights=power,minlength=nbin)
        maximum=maximum_increment**q
        moments[qi,good]=total[good]/counts[good]
        max_share[qi,good]=np.divide(maximum[good],total[good],out=np.zeros(good.sum()),where=total[good]>0)
    return moments,max_share


def collect(source,out):
    ensure_writable(out)
    previous=json.loads((source/'summary.json').read_text());meta=previous['metadata']
    db=get_db(target_db='BOM_advection');run=db.runs.find_one({'_id':meta['source_run']})
    if run is None or run['status']!='complete' or run['manifest_sha256']!=meta['source_manifest_sha256']:
        raise ValueError('Source publication differs from the spatial analysis')
    out.mkdir(parents=True,exist_ok=False)
    with np.load(source/'field_statistics.npz',allow_pickle=False) as archive:
        expected=2*archive['standardised'][:,:,:,0]
        expected_counts=archive['pairs'][:,:,:,0]
        storm_index=archive['storm_index'];ids=archive['storm_ids']
        times=archive['valid_times'];weights=archive['distance_weights'][:,:,0].transpose(2,0,1,3)
    n=len(ids);nb=len(EDGES)-1
    sums=np.zeros((n,2,2,len(Q),nb));fields=np.zeros((n,2,2,nb))
    maxima=np.zeros_like(sums);outcomes=Counter();identity=[];store=ResearchStore(db)
    verified=0;max_q2_difference=0.
    for row,record in enumerate(db.pairs.find({'run_id':meta['source_run']}).sort([('storm_id',1),('valid_time',1)])):
        if row>=len(times) or str(record['valid_time'])!=str(times[row]) or record['storm_id']!=str(ids[storm_index[row]]):
            raise ValueError('Pair ordering or inventory changed')
        outcomes[record['outcome']]+=1
        identity.append([record['storm_id'],str(record['valid_time']),str(record.get('payload_id')),record.get('payload_sha256'),record['outcome']])
        if record['outcome']=='unavailable':continue
        if record['outcome']!='vectors':raise ValueError('Unexpected source outcome')
        raw=store.fs.get(record['payload_id']).read()
        if hashlib.sha256(raw).hexdigest()!=record['payload_sha256']:raise ValueError('Payload checksum mismatch')
        with np.load(BytesIO(raw),allow_pickle=False) as a:
            xy=a['projected_xy_m']/1000;v=a['velocity_m_s'];accepted=~a['outlier_mask']
        if not np.isfinite(xy).all() or not np.isfinite(v).all():raise ValueError('Nonfinite source observations')
        i,j=np.triu_indices(len(v),1);delta_xy=xy[j]-xy[i]
        h=np.hypot(delta_xy[:,0],delta_xy[:,1])
        bins=np.minimum(np.searchsorted(EDGES,h,side='right')-1,nb-1)
        within=(h>0)&(h<=EDGES[-1]);dv=abs(v[j]-v[i]);storm=storm_index[row]
        for pop in range(2):
            mask=accepted if pop==0 else np.ones(len(v),bool)
            if mask.sum()<20:continue
            use=within&mask[i]&mask[j];b=bins[use]
            counts=np.bincount(b,minlength=nb);good=counts>=30
            for c in range(2):
                scale=v[mask,c].std(ddof=0)
                if scale<=0:continue
                if not np.array_equal(counts,expected_counts[row,pop,c]):raise ValueError('Pair support changed')
                moment,share=increment_moments(dv[use,c]/scale,b,counts)
                # Reproduce every available source q=2 field/bin, including NaN masks.
                ref=expected[row,pop,c]
                np.testing.assert_allclose(moment[2],ref,rtol=2e-6,atol=1e-8,equal_nan=True)
                if good.any():max_q2_difference=max(max_q2_difference,float(np.max(abs(moment[2,good]-ref[good]))))
                sums[storm,pop,c]+=np.nan_to_num(moment,nan=0)
                maxima[storm,pop,c]+=np.nan_to_num(share,nan=0)
                fields[storm,pop,c]+=good
        verified+=1
        if (row+1)%3000==0:print(f'Multi-q increments: {row+1}/{len(times)} pairs',flush=True)
    if sum(outcomes.values())!=len(times) or dict(outcomes)!=meta['source_outcomes']:
        raise ValueError('Incomplete source traversal')
    if digest(identity)!=meta['source_pair_inventory_sha256']:raise ValueError('Source pair identities changed')
    current=db.runs.find_one({'_id':meta['source_run']})
    if current['status']!='complete' or current['manifest_sha256']!=meta['source_manifest_sha256']:
        raise ValueError('Source publication changed')
    np.savez_compressed(out/'storm_moments.npz',sums=sums,fields=fields,max_pair_share_sums=maxima,
                        distance_weights=weights,storm_ids=ids,orders=Q)
    metadata={'source_run':meta['source_run'],'source_manifest_sha256':meta['source_manifest_sha256'],
        'source_pair_inventory_sha256':digest(identity),'source_directory':str(source),
        'source_sha256':{name:hashlib.sha256((source/name).read_bytes()).hexdigest()
                         for name in ('summary.json','field_statistics.npz')},
        'storms':n,'source_pairs':len(times),'source_outcomes':dict(outcomes),
        'verified_payloads':verified,'q2_max_absolute_field_difference':max_q2_difference,
        'orders':Q.tolist(),'primary_q_range':[1,3],'high_order_sensitivity':[3.5,4],
        'windows_km':WINDOWS,'seed':SEED,'bootstrap_replicates':1000,
        'source_q2_field_comparison':'passed for all eligible component/population bins',
        'eligibility':'same times and pairs for all q; >=20 vectors; >=30 pairs/bin; positive component std',
        'normalisation':'separate mean and std ddof0 per component, time and population',
        'weighting':'equal eligible valid-time within bin; equal component weights for shared',
        'collection_software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    atomic_json(out/'metadata.json',metadata)
    (out/'collection_snapshot.py').write_bytes(Path(__file__).read_bytes())
    return metadata


def simple_scaling_diagnostics(exponents,orders=Q):
    """Paired diagnostics: q2-anchored residuals and through-origin line/curvature.

    Last axis is q; preceding axes may be bootstrap draws. Equal q weights
    define the descriptive fit. The bootstrap preserves inter-order dependence.
    """
    z=np.asarray(exponents,float);orders=np.asarray(orders,float)
    q2=int(np.flatnonzero(orders==2)[0]);reference=z[...,q2,None]*orders/2
    answer={'q2_H':z[...,q2]/2,'q2_line_residual':z-reference}
    for label,mask in (('primary',orders<=3),('full',orders<=4)):
        q=orders[mask];selected=z[...,mask]
        slope=(selected@q)/np.dot(q,q)
        design=np.column_stack((q,q*(q-2)))
        coefficients=selected@np.linalg.pinv(design).T
        answer[label]={'H_origin_fit':slope,'origin_fit_residual':selected-slope[...,None]*q,
                       'quadratic_H':coefficients[...,0],'quadratic_curvature':coefficients[...,1]}
    return answer


def analyse(out):
    ensure_writable(out)
    metadata=json.loads((out/'metadata.json').read_text());n=metadata['storms']
    rng=np.random.default_rng(SEED)
    draws=rng.multinomial(n,np.full(n,1/n),size=metadata['bootstrap_replicates']).astype(float)
    results={};boot_exponents=np.zeros((2,3,len(WINDOWS),len(draws),len(Q)))
    with np.load(out/'storm_moments.npz',allow_pickle=False) as a:
        sums=a['sums'];counts=a['fields'];weights=a['distance_weights'];maxima=a['max_pair_share_sums']
        for p,population in enumerate(('accepted','tracked')):
            results[population]={}
            y=ratio_curves(sums[:,p].sum(0),counts[:,p].sum(0)[:,None,:])
            bw=(draws@weights[:,p].reshape(n,-1)).reshape(len(draws),2,-1)
            matrices=np.array([distance_matrix(weights[:,p,c].sum(0)) for c in range(2)])
            boot_matrices=np.array([[distance_matrix(w) for w in row] for row in bw])
            bc=(draws@counts[:,p].reshape(n,-1)).reshape(len(draws),2,-1)
            by=ratio_curves((draws@sums[:,p].reshape(n,-1)).reshape(len(draws),2,len(Q),-1),bc[:,:,None,:])
            share=ratio_curves(maxima[:,p].sum(0),counts[:,p].sum(0)[:,None,:])
            for c,name in enumerate(('U','V','shared')):
                values=y[c] if c<2 else y.mean(0)
                matrix=matrices[c] if c<2 else matrices.mean(0)
                curves=by[:,c] if c<2 else by.mean(1)
                bmatrix=boot_matrices[:,c] if c<2 else boot_matrices.mean(1)
                record={'structure_functions':values,'effective_distance_km':np.exp(matrix@np.log(FINE_MID)),
                        'max_pair_share_mean':share[c] if c<2 else share.mean(0),'windows':{}}
                for wi,window in enumerate(WINDOWS):
                    fits=[fit_power(v,matrix,window) for v in values]
                    for b,(bcurves,bm) in enumerate(zip(curves,bmatrix)):
                        for qi in range(len(Q)):
                            boot_exponents[p,c,wi,b,qi]=fit_power(bcurves[qi],bm,window)['exponent']
                    z=np.array([f['exponent'] for f in fits]);samples=boot_exponents[p,c,wi]
                    point=simple_scaling_diagnostics(z);bootstrap=simple_scaling_diagnostics(samples)
                    diagnostics={}
                    for label in ('primary','full'):
                        diagnostics[label]={k:{'estimate':v,'ci95':np.quantile(bootstrap[label][k],[.025,.975],axis=0)}
                                             for k,v in point[label].items()}
                    record['windows'][f'{window[0]}-{window[1]}']={
                        'fits':fits,'exponents':z,'exponent_ci95':np.quantile(samples,[.025,.975],axis=0),
                        'q2_H':point['q2_H'],'q2_H_ci95':np.quantile(bootstrap['q2_H'],[.025,.975]),
                        'q2_line_residual':point['q2_line_residual'],
                        'q2_line_residual_ci95':np.quantile(bootstrap['q2_line_residual'],[.025,.975],axis=0),
                        'simple_scaling':diagnostics}
                results[population][name]=record
                print(f'{population} {name}: paired q fits and endpoint checks complete',flush=True)
        # Contribution to the shared primary S_q, averaged over primary bins.
        primary=(EDGES[:-1]>=30)&(EDGES[1:]<=100)
        fractions=[]
        for qi in range(len(Q)):
            contribution=np.mean(ratio_curves(sums[:,0,:,qi,:],counts[:,0].sum(0)[None,:,:])[:,:,primary],axis=(1,2))
            fractions.append(contribution/contribution.sum())
        fractions=np.array(fractions)
        concentration={'storm_ids':a['storm_ids'].tolist(),'storm_fraction':fractions,
            'max_storm_fraction':fractions.max(1),'effective_storm_number':1/np.sum(fractions**2,axis=1)}
    np.savez_compressed(out/'bootstrap_exponents.npz',exponents=boot_exponents,orders=Q,windows_km=WINDOWS)
    answer={'metadata':metadata,'results':results,'concentration':concentration,
            'analysis_software_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (out/'analysis_snapshot.py').write_bytes(Path(__file__).read_bytes())
    atomic_json(out/'summary.json',clean(answer))
    return clean(answer)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=SOURCE)
    parser.add_argument('--analysis-id',default='q_sweep_v1')
    parser.add_argument('--from-cache',type=Path)
    parser.add_argument('--render-only',type=Path)
    parser.add_argument('--fig-dir',type=Path,default=FIGS)
    args=parser.parse_args(argv)
    if Path(args.analysis_id).name!=args.analysis_id or args.analysis_id in ('.','..'):
        parser.error('Use a simple analysis ID')
    out=args.render_only or args.from_cache or ROOT/args.analysis_id
    if args.render_only:summary=json.loads((out/'summary.json').read_text())
    else:
        if not args.from_cache:collect(args.source,out)
        summary=analyse(out)
    from .q_sweep_figures import render
    render(out,summary,args.fig_dir)
    return 0


if __name__=='__main__':raise SystemExit(main())
