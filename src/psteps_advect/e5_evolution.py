"""Controlled 250-km rainfall evolution with a fixed Gaussian8 LK response."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import inspect
import json
from pathlib import Path
import shutil
from types import SimpleNamespace
from unittest.mock import patch

import cv2
import numpy as np
from pysteps import extrapolation
from pysteps.cascade.bandpass_filters import filter_gaussian
from pysteps.cascade.decomposition import decomposition_fft
from pysteps_param import gen_calibrated_stoch_field
from pysteps_param.steps_params import StepsParameters
from pysteps_param import shared_utils

from .cases_io import atomic_json
from .e2_sources import ROOT, checksum, serial, software
from .e2_backward import measure, publish
from .e2_experiment import checkpoint, exclusive
from .e2_numerics import paired_budget, variogram_budget
from .e2_placement import descriptors
from .e2_analysis import bootstrap_mean
from .e2_verification import checksum_bytes

BURN_IN = 12
CONFIG = dict(n_rows=250,n_cols=250,p_size=1000.,n_cascade_levels=7,
              n_forecasts=1,n_ensembles=1,alpha=2.72,ht=.81,timestep=300.,
              ar_order=2,rain_threshold=1.,scale_break_km=15.,transform='dB')


def identity():
    import pysteps_param.model_config as model_config
    import pysteps_param.cascade_utils as cascade_utils
    result=software()
    paths=[Path(__file__),Path(inspect.getfile(shared_utils)),Path(inspect.getfile(StepsParameters)),
           Path(inspect.getfile(model_config)),Path(inspect.getfile(cascade_utils)),
           Path(inspect.getfile(filter_gaussian)),Path(inspect.getfile(decomposition_fft)),
           Path(inspect.getfile(shared_utils.estimate_ar_params_yw))]
    return {**result,'sources':{**result['sources'],**{str(p):checksum(p) for p in paths}}}


def temporal_guide():
    """Read-only equal-storm quartiles; positive estimates, not evolution truth."""
    from pysteps_param import get_db
    query={'metadata.archive.run_id':'syd_2025_archive_v2'}
    projection={'metadata.archive.storm_id':1,'metadata.valid_time':1,'corl_zero':1,'temporal_status':1}
    rows=list(get_db(target_db='BOM').params.find(query,projection).sort('_id',1))
    groups=defaultdict(list)
    for row in rows:
        value=row.get('corl_zero')
        if value is not None and np.isfinite(value) and value>0:
            groups[row['metadata']['archive']['storm_id']].append(float(value))
    values=[float(np.median(v)) for v in groups.values()]
    if len(values)!=107:
        raise ValueError('Expected the complete 107-storm guide')
    fast,median,slow=np.quantile(values,[.25,.5,.75])
    return dict(source='BOM.params / syd_2025_archive_v2',query=query,fields=len(rows),
        finite_positive_fields=sum(map(len,groups.values())),storms=len(groups),source_rows=serial(rows),
        storm_medians={k:float(np.median(v)) for k,v in groups.items()},
        levels_minutes=dict(slow=float(slow),median=float(median),fast=float(fast)),
        interpretation='Qualitative motion-dependent guide; original Lagrangian parameters were retained after the Matérn/OK motion correction. Not evolution truth.')


def parameters(rain_parameters, corl_zero):
    lags=shared_utils.calc_model_auto_cors(CONFIG,corl_zero)
    if lags.shape!=(7,2) or not np.isfinite(lags).all():
        raise ValueError('Invalid temporal lags on the 250-km domain')
    return StepsParameters(metadata={'experiment':'E5'},**rain_parameters,corl_zero=float(corl_zero),
                           lag_1=lags[:,0].tolist(),lag_2=lags[:,1].tolist())


def advance(histories, flow, params, band, innovation, coordinates):
    """Use native update_field with explicit seeded noise, without core edits.

    The native API has no RNG argument. Substitute its noise factory only for
    this call, inside a single-threaded worker; all AR, advection, recomposition
    and marginal operations remain native. Restore the factory even on failure.
    """
    if innovation.shape!=(250,250):
        raise ValueError('Innovations must use the 250-km target domain')
    with patch.object(shared_utils,'gen_calibrated_stoch_field',
                      return_value=SimpleNamespace(field=innovation)):
        field=shared_utils.update_field(histories,flow,params,band,CONFIG,
                                       advection_coordinates=coordinates)
    return field,decomposition_fft(field,band,compute_stats=True,normalize=True)


def sequence(seed, flow, params, innovations, band, coordinates):
    """Exactly 12 updates followed by one scored step; same two-slot seed state."""
    if seed.shape!=(250,250) or len(innovations)!=13:
        raise ValueError('A 250-km seed and exactly 13 innovations are required')
    initial=decomposition_fft(seed,band,compute_stats=True,normalize=True)
    histories=[initial,initial]
    diagnostics=[];before=None
    for step,innovation in enumerate(innovations,1):
        previous=histories[0]
        field,nxt=advance(histories,flow,params,band,innovation,coordinates)
        # This is an empirical model-lag diagnostic, including nonlinear feedback.
        from scipy.ndimage import map_coordinates
        prior=np.array([map_coordinates(a,coordinates[1],order=1,mode='constant',
                                        cval=0.,prefilter=False) for a in previous['cascade_levels']])
        corr=[float(np.corrcoef(a.ravel(),b.ravel())[0,1])
              for a,b in zip(prior,nxt['cascade_levels'])]
        diagnostics.append(dict(update=step,field_sha256=checksum_bytes(field),
            rain_fraction=float((field>0).mean()),wet_mean_dbr=float(field[field>0].mean()),
            realised_advected_cascade_lag1=corr))
        histories=[nxt,previous]
        if step==BURN_IN:
            before=field.copy()
    return before,field,diagnostics


def prepare(parent,output,stage='pilot',guide_path=None):
    parent,output=Path(parent).resolve(),Path(output).resolve()
    if output.exists():
        raise ValueError('Use a new evolution archive')
    c=json.loads((parent/'experiment.json').read_text())
    if c['software']!=software():
        raise ValueError('Parent E2 implementation/dependencies changed; freeze an explicit comparison first')
    accepted=json.loads((parent/'final_acceptance.json').read_text())
    if not accepted['execution_complete'] or not accepted['numerical_audit_passed']:
        raise ValueError('Parent E2 must be complete and numerically accepted')
    guide=json.loads(Path(guide_path).read_text()) if guide_path else temporal_guide()
    jobs=[j for j in c['jobs'] if stage=='main' or (j['split']=='development' and j['block']<4)]
    inputs=[]
    for job in jobs:
        for beta in c['betas']:
            for amp in c['amplitudes']:
                key=f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
                record=checkpoint(parent,key)
                inputs.append(dict(key=key,path=str(parent/'pairs'/f'{key}.npz'),
                    sha256=record['payload_sha256'],record_sha256=checksum(parent/'pairs'/f'{key}.json')))
    output.mkdir(parents=True)
    atomic_json(output/'temporal_guide.json',serial(guide))
    config=dict(schema=1,stage=stage,time_zone='UTC',prepared_utc=datetime.now(timezone.utc).isoformat(),
        parent=str(parent),parent_manifest_sha256=checksum(parent/'experiment.json'),
        parent_acceptance_sha256=checksum(parent/'final_acceptance.json'),sources=c['sources'],jobs=jobs,
        inputs=inputs,betas=c['betas'],amplitudes=c['amplitudes'],domain=[250,250],
        timestep_seconds=300,burn_in_updates=12,scored_transition=[12,13],model=CONFIG,
        rates=guide['levels_minutes'],temporal_guide_sha256=checksum(output/'temporal_guide.json'),
        fixed_forward_model=dict(sigma_km=8.,gain=1.,complete_kernel_truncate_sigma=4.),
        boundary='Native cascade anomalies padded with zero; final scored images share the native NaN transport-source mask; 10-km endpoint exclusion.',
        pairing='Identical two-slot seed state, innovations and motion within block across rates; no post-burn-in field equality required.',
        protocol_sha256=checksum(ROOT/'docs/e5_evolution_protocol.md'),software=identity())
    atomic_json(output/'experiment.json',serial(config))
    shutil.copyfile(ROOT/'docs/e5_evolution_protocol.md',output/'frozen_protocol.md')
    folder=output/'software';folder.mkdir()
    for i,path in enumerate(config['software']['sources']):
        shutil.copyfile(path,folder/f'{i:02d}_{Path(path).name}')
    return config


def validate(output):
    output=Path(output);c=json.loads((output/'experiment.json').read_text())
    if identity()!=c['software']:
        raise ValueError('Evolution software changed; use a new archive')
    for filename,key in [('frozen_protocol.md','protocol_sha256'),('temporal_guide.json','temporal_guide_sha256')]:
        if checksum(output/filename)!=c[key]:raise ValueError('Frozen experiment input changed')
    parent=Path(c['parent'])
    if checksum(parent/'experiment.json')!=c['parent_manifest_sha256'] or checksum(parent/'final_acceptance.json')!=c['parent_acceptance_sha256']:
        raise ValueError('Parent acceptance changed')
    return c


def finite_moments(field):
    values=np.asarray(field)[np.isfinite(field)]
    wet=values[values>0]
    return dict(valid_fraction=float(np.isfinite(field).mean()),
        rain_fraction=float(np.mean(values>0)),wet_mean_dbr=float(wet.mean()) if len(wet) else None,
        wet_sd_dbr=float(wet.std()) if len(wet) else None)


def support_score(arrays):
    use=arrays['gaussian8_eligible']
    if use.sum()<20:return dict(status='insufficient_gaussian8_support',n=int(use.sum()))
    t,p,y=arrays['predictions'][0,use],arrays['predictions'][3,use],arrays['velocity_m_s'][use]
    curves,counts=variogram_budget(arrays['xy'][use],t,p,y)
    return dict(status='scorable',n=int(use.sum()),budget=paired_budget(t,p,y),
                curves=curves,pair_counts=counts)


def matched_scores(a,b):
    ia=np.flatnonzero(a['gaussian8_eligible']);ib=np.flatnonzero(b['gaussian8_eligible'])
    lookup={tuple(q):i for i,q in zip(ib,b['xy'][ib])}
    pairs=[(i,lookup[tuple(a['xy'][i])]) for i in ia if tuple(a['xy'][i]) in lookup]
    if len(pairs)<20:return dict(n=len(pairs),status='insufficient_exact_location_intersection')
    result=dict(n=len(pairs),status='scorable')
    for name,z,ix in [('transport',a,[i for i,j in pairs]),('evolving',b,[j for i,j in pairs])]:
        result[name]=paired_budget(z['predictions'][0,ix],z['predictions'][3,ix],z['velocity_m_s'][ix])
    return serial(result)


def one_block(arguments):
    output,c,job=arguments;output=Path(output);cv2.setNumThreads(1)
    sources=[s for s in c['inputs'] if s['key'].startswith(f'e{job["environment"]}_m{job["block"]:03d}_')]
    keys=[s['key']+f'_{rate}_{condition}' for s in sources for rate in c['rates'] for condition in ['transport','evolving']]
    if all(checkpoint(output,key) is not None for key in keys):return len(keys)
    e=next(e for e in c['sources']['environments'] if e['environment']==job['environment'])
    rp=e['rain_parameters'];base=StepsParameters(metadata={'experiment':'E5'},**rp)
    rng=np.random.default_rng([2026112605,job['environment'],job['block'],17])
    innovations=[gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
    innovation_hashes=[checksum_bytes(a) for a in innovations]
    band=filter_gaussian((250,250),7)
    for source in sources:
        path=Path(source['path'])
        if checksum(path)!=source['sha256'] or checksum(path.with_suffix('.json'))!=source['record_sha256']:
            raise ValueError('Frozen parent payload changed')
        with np.load(path) as old:
            seed=old['before_dbr'].copy();motion=old['prescribed_velocity'].copy()
            parent_map=old['backward_displacement'].copy()
        flow=motion*.3;coordinates=shared_utils.prepare_advection_coordinates(flow,2)
        for rate,time in c['rates'].items():
            pair_keys=[source['key']+f'_{rate}_{condition}' for condition in ['transport','evolving']]
            if all(checkpoint(output,key) is not None for key in pair_keys):continue
            params=parameters(rp,time)
            before,evolved,diagnostics=sequence(seed,flow,params,innovations,band,coordinates)
            images,backward=extrapolation.get_method('semilagrangian')(before,flow,1,outval=np.nan,
                return_displacement=True,n_iter=1,interp_order=1,map_coordinates_mode='constant')
            assert np.array_equal(backward,parent_map,equal_nan=True)
            control=images[0];evolved=evolved.copy();evolved[~np.isfinite(control)]=np.nan
            measured=[]
            for condition,after in [('transport',control),('evolving',evolved)]:
                arrays,record=measure(before,after,backward,c['sources']['lk_parameters'])
                record.update(key=source['key']+f'_{rate}_{condition}',job=job,
                    beta=float(source['key'].split('_b')[1].split('_')[0]),
                    amplitude=float(source['key'].split('_a')[1]),rate=rate,condition=condition,
                    domain=[250,250],burn_in_updates=12,scored_transition=[12,13],
                    corl_zero_minutes=time,prescribed_lag1=params.lag_1,prescribed_lag2=params.lag_2,
                    parent_payload_sha256=source['sha256'],seed_field_sha256=checksum_bytes(seed),
                    innovation_hashes=innovation_hashes,updates=diagnostics,
                    rainfall_before=descriptors(before),rainfall_after=finite_moments(after),
                    fixed_gaussian8=support_score(arrays))
                arrays.update(seed_dbr=seed,before_dbr=before,after_dbr=after,
                              prescribed_velocity=motion,backward_displacement=backward)
                measured.append((arrays,record))
            matched=matched_scores(measured[0][0],measured[1][0])
            for arrays,record in measured:
                record['matched_locations']=matched
                if checkpoint(output,record['key']) is None:publish(output,record['key'],arrays,record)
    return len(keys)


def run(output,workers=4):
    output=Path(output)
    with exclusive(output/'.lock'):
        c=validate(output);total=0
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures=[pool.submit(one_block,(str(output),c,j)) for j in c['jobs']]
            for i,future in enumerate(as_completed(futures),1):
                total+=future.result();print(f'E5: {i}/{len(c["jobs"])} blocks; {total} scored pairs',flush=True)
        atomic_json(output/'execution.json',dict(complete=True,blocks=len(c['jobs']),pairs=total,
                                               completed_utc=datetime.now(timezone.utc).isoformat()))


def audit(output):
    """Check every outcome; repeat a complete 13-update native branch per environment."""
    from scipy.ndimage import map_coordinates
    output=Path(output);c=validate(output);count=0;rechecks=[]
    for source in c['inputs']:
        if checksum(source['path'])!=source['sha256']:raise ValueError('Parent changed')
        for rate in c['rates']:
            records=[]
            for condition in ['transport','evolving']:
                key=source['key']+f'_{rate}_{condition}';record=checkpoint(output,key)
                if record is None:raise ValueError('Evolution archive incomplete')
                with np.load(source['path']) as parent,np.load(output/'pairs'/f'{key}.npz') as z:
                    assert z['before_dbr'].shape==(250,250)
                    np.testing.assert_array_equal(z['seed_dbr'],parent['before_dbr'])
                    np.testing.assert_array_equal(z['prescribed_velocity'],parent['prescribed_velocity'])
                    np.testing.assert_array_equal(z['backward_displacement'],parent['backward_displacement'])
                    yy,xx=np.indices((250,250));coords=np.stack([xx,yy])+z['backward_displacement']
                    rendered=map_coordinates(z['before_dbr'],[coords[1],coords[0]],order=1,mode='constant',cval=np.nan,prefilter=False)
                    assert np.array_equal(np.isfinite(z['after_dbr']),np.isfinite(rendered))
                    if condition=='transport':np.testing.assert_allclose(z['after_dbr'],rendered,atol=1e-10,equal_nan=True)
                    assert record['burn_in_updates']==12 and len(record['updates'])==13
                    assert checksum_bytes(z['before_dbr'])==record['updates'][11]['field_sha256']
                    assert checksum_bytes(z['seed_dbr'])==record['seed_field_sha256']
                    actual=support_score(z)
                    assert actual['n']==record['fixed_gaussian8']['n']
                    if actual['status']=='scorable':
                        for term in ['mse_e','mse_d','mse_r','cross_dr']:
                            np.testing.assert_allclose(actual['budget'][term],record['fixed_gaussian8']['budget'][term],atol=1e-12)
                    valid=z['truth_valid']
                    np.testing.assert_allclose(z['interval_velocity'][:,valid],z['backward_displacement'][:,valid]/.3,atol=1e-12)
                    assert not (z['gaussian8_eligible']&z['outlier_mask']).any()
                    assert z['boundary_valid'][z['gaussian8_eligible']].all()
                    if record['job']['block']==0 and record['beta']==2.7 and record['amplitude']==.75 and rate=='median' and condition=='evolving':
                        e=next(e for e in c['sources']['environments'] if e['environment']==record['job']['environment'])
                        rng=np.random.default_rng([2026112605,e['environment'],0,17]);rp=e['rain_parameters']
                        innovations=[gen_calibrated_stoch_field(StepsParameters(metadata={'experiment':'E5'},**rp),250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
                        assert [checksum_bytes(a) for a in innovations]==record['innovation_hashes']
                        flow=z['prescribed_velocity']*.3
                        before,after,trace=sequence(z['seed_dbr'],flow,parameters(rp,c['rates'][rate]),innovations,
                            filter_gaussian((250,250),7),shared_utils.prepare_advection_coordinates(flow,2))
                        np.testing.assert_array_equal(before,z['before_dbr'])
                        np.testing.assert_array_equal(after[np.isfinite(rendered)],z['after_dbr'][np.isfinite(rendered)])
                        assert serial(trace)==record['updates']
                        fresh,_=measure(before,z['after_dbr'],z['backward_displacement'],c['sources']['lk_parameters'])
                        for name in ['detected_xy','xy','tracked_uv_pixels','outlier_mask']:
                            np.testing.assert_array_equal(fresh[name],z[name])
                        rechecks.append(key)
                records.append(record);count+=1
            assert records[0]['updates']==records[1]['updates']
            assert records[0]['innovation_hashes']==records[1]['innovation_hashes']
    first=c['jobs'][0];key=c['inputs'][0]['key']+'_slow_transport'
    old=checkpoint(output,key)['payload_sha256'];one_block((str(output),c,first));assert checkpoint(output,key)['payload_sha256']==old
    result=dict(passed=True,pairs=count,blocks=len(c['jobs']),complete_sequence_and_lk_rechecks=rechecks,
        source_identity=True,parent_unchanged=True,domain_250km=True,burn_in_12=True,
        native_transport=True,direct_truth=True,signed_budgets=True,immutable_resume=True,
        experiment_sha256=checksum(output/'experiment.json'))
    atomic_json(output/'verification.json',result);return result


def report(output):
    output=Path(output);c=validate(output)
    verified=json.loads((output/'verification.json').read_text())
    if not verified['passed']:raise ValueError('Audit required before reporting')
    rng=np.random.default_rng(2026112606);groups=defaultdict(list)
    for source in c['inputs']:
        for rate in c['rates']:
            a=checkpoint(output,source['key']+f'_{rate}_transport');b=checkpoint(output,source['key']+f'_{rate}_evolving')
            groups[(a['job']['environment'],a['beta'],a['amplitude'],rate)].append((a,b))
    summaries=[]
    for (environment,beta,amplitude,rate),pairs in sorted(groups.items()):
        delta=[];absolute=[]
        for a,b in sorted(pairs,key=lambda pair:pair[0]['job']['block']):
            if a['fixed_gaussian8']['status']=='scorable' and b['fixed_gaussian8']['status']=='scorable':
                x=np.array(a['fixed_gaussian8']['budget']['mse_r']);y=np.array(b['fixed_gaussian8']['budget']['mse_r'])
                delta.append(float(np.mean(y-x)));absolute.append(float(np.mean(y)))
            else:delta.append(np.nan);absolute.append(np.nan)
        summaries.append(dict(environment=environment,beta=beta,amplitude=amplitude,rate=rate,
            blocks=len(pairs),paired_support=int(np.isfinite(delta).sum()),
            residual_mse_increase_m2_s2=bootstrap_mean(delta,rng),
            evolved_residual_mse_m2_s2=bootstrap_mean(absolute,rng),
            transport_scorable=sum(a['fixed_gaussian8']['status']=='scorable' for a,b in pairs),
            evolving_scorable=sum(b['fixed_gaussian8']['status']=='scorable' for a,b in pairs),
            exact_location_scorable=sum(b['matched_locations']['status']=='scorable' for a,b in pairs)))
    contrasts=[]
    for environment,beta,amplitude,rate in sorted(groups):
        if rate=='median':continue
        other={a['job']['block']:(a,b) for a,b in groups[(environment,beta,amplitude,'median')]}
        differences=[]
        for a,b in groups[(environment,beta,amplitude,rate)]:
            ma,mb=other[a['job']['block']]
            members=[a,b,ma,mb]
            if all(r['fixed_gaussian8']['status']=='scorable' for r in members):
                losses=[np.mean(r['fixed_gaussian8']['budget']['mse_r']) for r in members]
                differences.append(float((losses[1]-losses[0])-(losses[3]-losses[2])))
            else:differences.append(np.nan)
        contrasts.append(dict(environment=environment,beta=beta,amplitude=amplitude,rate=rate,
            reference='median',contrast='Difference in (evolved minus own transport) residual MSE',
            residual_mse_increase_contrast_m2_s2=bootstrap_mean(differences,rng)))
    result=dict(complete=True,stage=c['stage'],blocks=len(c['jobs']),temporal_branches=len(c['inputs'])*3,
        scored_pairs=verified['pairs'],rates_minutes=c['rates'],burn_in_updates=12,domain_km=[250,250],
        fixed_sigma_km=8.,gain=1.,conditions=summaries,paired_rate_contrasts=contrasts,
        interpretation='Paired within-branch evolved minus transport controls. Native AR(2) plus marginal feedback; finite burn-in with accepted seed memory. No width refit, independent-noise model, or observed evolution truth claim.')
    atomic_json(output/'summary.json',serial(result));return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=['prepare','run','audit','report'])
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--parent',type=Path)
    parser.add_argument('--stage',choices=['pilot','main'],default='pilot');parser.add_argument('--guide',type=Path)
    parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    if args.command=='prepare':result=prepare(args.parent,args.output,args.stage,args.guide)
    elif args.command=='run':result=run(args.output,args.workers)
    elif args.command=='audit':result=audit(args.output)
    else:result=report(args.output)
    if result is not None:print(json.dumps(serial(result),indent=2))


if __name__=='__main__':main()
