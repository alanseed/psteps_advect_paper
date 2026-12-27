"""Screened rainfall-observation E2/E5 pilots; both track t0 -> t-5."""
import argparse
from datetime import datetime,timezone
from hashlib import sha256
from importlib import util
from importlib.metadata import version
import inspect
import json
from pathlib import Path
import shutil
import sys

import bson
import cv2
import numpy as np
from pysteps import extrapolation
from pysteps_param import get_db,gen_calibrated_stoch_field
from pysteps_param.steps_params import StepsParameters
from pysteps_param.rain_stats_compute import power_spectrum_1D

from .rainfall_observation import observe,parameter_screen,attempts,ObservationQAError
from .e2_sources import checksum,digest,serial
from .e2_backward import measure
from .e2_placement import centre_rain
from .e2_experiment import exclusive
from .e2_numerics import METHODS
from .perimeter_experiment import save_npz

ROOT=Path(__file__).resolve().parents[2]
RUNS=Path.home()/'data/alan/psteps_advect_data/runs'
E1=RUNS/'paper/event_characterisation/syd_2025_characterisation_v1'
PARENT2=RUNS/'paper/lk_response/e2_ok_main_v1'
PARENT5=RUNS/'paper/lk_response/e5_evolution_main_v1'
E5_SOURCE=Path('/home/alanseed/alan/psteps_advect_paper/src/psteps_advect/e5_evolution.py')


def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(serial(value),indent=2,allow_nan=False)+'\n');temporary.replace(path)


def params_from_record(record):
    r=record['rainfall']
    return dict(mean_db=r['latent_mean_db'],stdev_db=r['latent_stdev_db'],rain_fraction=r['rain_fraction'],beta_1=r['beta_1'],beta_2=r['beta_2'])


def prepare(output):
    output.mkdir(parents=True,exist_ok=False)
    c2=json.loads((PARENT2/'experiment.json').read_text());c5=json.loads((PARENT5/'experiment.json').read_text())
    records=[json.loads(line) for line in (E1/'per_time.jsonl').read_text().splitlines()]
    descriptors=['rain_fraction','ordinary_stdev_db','beta_1','beta_2']
    db=get_db(target_db='BOM_advection');environments=[];candidate_rows=[]
    for old in c2['sources']['environments']:
        screen=parameter_screen(old['rain_parameters'])
        candidates=[]
        for record in records:
            if record['storm_id']!=old['storm_id']:continue
            rain=record.get('rainfall',{})
            if any(rain.get(k) is None for k in descriptors+['latent_mean_db','latent_stdev_db']):continue
            parameters=params_from_record(record);assessment=parameter_screen(parameters)
            eligible=(assessment['compatible'] and .01<=parameters['rain_fraction']<1 and record.get('rainfall_spectrum_status')=='available')
            values=np.array([rain[k] for k in descriptors]);scales=np.array(old['iqrs']);targets=np.array(old['target_medians'])
            distance=float(np.mean(abs(values[scales>0]-targets[scales>0])/scales[scales>0]))
            candidate_rows.append(dict(environment=old['environment'],time=record['valid_time'],parameter_id=record['rainfall_parameter_id'],
                screen=assessment,distance=distance,eligible=eligible))
            if eligible:candidates.append((distance,record['valid_time'],record))
        if screen['compatible']:
            selected=next(r for r in records if r['storm_id']==old['storm_id'] and r['valid_time'].replace(' ','T')+'Z'==old['source_time_utc'])
        else:
            if not candidates:raise ValueError('No QA-compatible replacement in original storm')
            selected=min(candidates,key=lambda r:(r[0],r[1]))[2]
        doc=db.field_parameters.find_one({'_id':bson.ObjectId(selected['rainfall_parameter_id'])})
        if digest(doc)!=selected['rainfall_parameter_sha256']:raise ValueError('BOM source document changed')
        (output/f'field_environment_{old["environment"]}.bson').write_bytes(bson.BSON.encode(doc))
        new=dict(old,rain_parameters=params_from_record(selected),source_time_utc=selected['valid_time'].replace(' ','T')+'Z',
            source_parameter_id=str(doc['_id']),field_parameter_sha256=digest(doc),scale_break_km=doc['scale_break_km'],
            observed=selected['rainfall'],source_pair_sha256=selected['source_pair_sha256'],source_payload_sha256=selected['source_payload_sha256'],
            transform=doc['transform'],latent_fit_cutoff_dbr=doc['nonzero_fit']['lower_limit_dbr'],
            original_source_time_utc=old['source_time_utc'],original_screen=screen,screen=parameter_screen(params_from_record(selected)),
            replacement=not screen['compatible'])
        new['distance']=float(np.mean(abs(np.array([selected['rainfall'][k] for k in descriptors])[scales>0]-targets[scales>0])/scales[scales>0]))
        environments.append(new)
    jobs=[]
    for environment in range(6):
        for job in sorted([j for j in c2['jobs'] if j['environment']==environment],key=lambda j:j['block'])[:2]:
            inputs2=[]
            for beta in c2['betas']:
                for amplitude in c2['amplitudes']:
                    key=f'e{environment}_m{job["block"]:03d}_b{beta:.1f}_a{amplitude:.2f}'
                    path=PARENT2/'pairs'/f'{key}.npz';record=json.loads(path.with_suffix('.json').read_text())
                    if checksum(path)!=record['payload_sha256']:raise ValueError('Parent E2 payload checksum failure')
                    inputs2.append(dict(key=key,path=str(path),sha256=record['payload_sha256'],beta=beta,amplitude=amplitude))
            key5=f'e{environment}_m{job["block"]:03d}_b2.7_a0.75_slow_transport'
            path5=PARENT5/'pairs'/f'{key5}.npz';cp5=json.loads(path5.with_suffix('.json').read_text())
            if checksum(path5)!=cp5['payload_sha256']:raise ValueError('Parent E5 payload checksum failure')
            jobs.append(dict(job,block_id=f'e{environment}_m{job["block"]:03d}',e2_inputs=inputs2,
                e5_motion_input=dict(path=str(path5),sha256=cp5['payload_sha256'])))
    shutil.copyfile(E5_SOURCE,output/'frozen_e5_evolution.py')
    for label,parent in [('e2',PARENT2),('e5',PARENT5)]:
        shutil.copyfile(parent/'experiment.json',output/f'parent_{label}_experiment.json')
    c=dict(schema=1,created_utc=datetime.now(timezone.utc).isoformat(),environments=environments,jobs=jobs,
        parent_e2=str(PARENT2),parent_e5=str(PARENT5),parents_sha256={str(p/'experiment.json'):checksum(p/'experiment.json') for p in [PARENT2,PARENT5]},
        e1_source_sha256=checksum(E1/'per_time.jsonl'),frozen_e5_source_sha256=checksum(output/'frozen_e5_evolution.py'),
        e2_betas=c2['betas'],e2_amplitudes=c2['amplitudes'],e2_mean=c2['sources']['mean_velocity_m_s'],e2_sd_reference=c2['sources']['sd_reference_m_s'],
        e5_mean=c5['sources']['mean_velocity_m_s'],e5_sd_reference=c5['sources']['sd_reference_m_s'],e5_amplitude=.75,e5_beta=2.7,
        rates=c5['rates'],nominal_chi30={k:5/(v*(30/250)**.81) for k,v in c5['rates'].items()},
        lk_parameters=c2['sources']['lk_parameters'],independent_blocks=12,e2_pairs=108,e5_pairs=72,maximum_attempts=5,
        tracking_direction='backward',detected_time_minutes=0,tracked_to_minutes=-5,
        truth='Direct saved destination-to-source map at t0; same direction as t0 -> t-5 tracking; no sign reversal or inversion',
        observation='Internal dBR -> thresholded mm/h at 1 mm/h -> output QA <=200 -> native 0.1mm/h packing/decoding -> dBR; explicit transport availability masks preserved',
        internal='Continuous internal states transported/evolved before observation; output clipping never fed back to the AR histories. Initial E5 histories are the storage-equivalent initial observed scene, in both slots, as an observed-history initialisation.',
        placement='Original wet-centroid integer placement rule; apply identical shift to continuous initial state and declare newly exposed placement area dry (-.1); native transport inflow remains unavailable',
        e5_sequence='Same 13 seeded innovations shared across rates; exactly 12 burn-in updates and score 12->13, each with its own final-step transport-only control. QA on every emitted update, no feedback of output observation.',
        resampling='Only observation/generation QA rejection retries whole block with new paired rain/innovation streams; motion stays frozen. No retries for calibration distance, feature count, tracking errors or support.',
        retry_seed_namespace=2026120201,innovation_seed_namespace=2026112605,innovation_retry_seed_namespace=2026120205,
        transaction='Block checkpoint is publication marker. Incomplete blocks can be recomputed with the same identity; only files from a completed block are accepted.',
        inference='Compact conditional development pilots, not full-run acceptance or independent population validation. Original E2 and E5 motion calibrations are intentionally distinct and held fixed.')
    if c2['sources']['lk_parameters']!=c5['sources']['lk_parameters']:raise ValueError('E2 and E5 LK settings differ')
    write(output/'screen_candidates.json',candidate_rows);write(output/'experiment.json',c)
    print(json.dumps(serial([dict(environment=e['environment'],replacement=e['replacement'],time=e['source_time_utc'],peak=e['screen']['upper_mm_h']) for e in environments]),indent=2),flush=True)


def load_e5(output,c):
    path=output/'frozen_e5_evolution.py'
    if checksum(path)!=c['frozen_e5_source_sha256']:raise ValueError('Frozen E5 source changed')
    name='psteps_advect._frozen_corrected_e5'
    spec=util.spec_from_file_location(name,path);module=util.module_from_spec(spec);sys.modules[name]=module;spec.loader.exec_module(module)
    return module


def freeze(output,c,g):
    from . import rainfall_observation,e2_backward,e2_numerics,e2_placement,perimeter_experiment
    from pysteps_param import shared_utils,stochastic_generator,model_config,cascade_utils
    from pysteps_param import transformer,generation_qa
    from pysteps_param.db.core import nc_utils
    from pysteps_param_bom_cases.event_lk import support_at
    from pysteps.tracking.lucaskanade import track_features
    from pysteps.feature.shitomasi import detection
    from pysteps.utils.cleansing import detect_outliers
    from pysteps_param.advection.sparse import prepare_lk_images,extract_sparse_vectors
    from pysteps.utils.images import morph_opening
    funcs=[g,rainfall_observation,e2_backward,e2_numerics,e2_placement,perimeter_experiment,shared_utils,stochastic_generator,
        model_config,cascade_utils,track_features,detection,detect_outliers,prepare_lk_images,extract_sparse_vectors,morph_opening,
        StepsParameters,extrapolation.get_method('semilagrangian'),g.decomposition_fft,g.filter_gaussian,transformer,generation_qa,nc_utils,support_at]
    paths=sorted({Path(inspect.getfile(f)).resolve() for f in funcs}|{Path(__file__).resolve(),Path(cv2._native.__file__).resolve()})
    state=dict(config_sha256=checksum(output/'experiment.json'),sources={str(p):checksum(p) for p in paths},
        packages={name:version(name) for name in ['numpy','scipy','pysteps','pysteps-param','opencv-python']},
        field_sources={p.name:checksum(p) for p in sorted(output.glob('field_environment_*.bson'))})
    path=output/'execution.json'
    if path.exists():
        if json.loads(path.read_text())!=state:raise ValueError('Numerical execution identity changed')
    else:
        folder=output/'frozen_source';folder.mkdir()
        for i,p in enumerate(paths):
            if p.suffix=='.py':shutil.copyfile(p,folder/f'{i:02d}_{p.name}')
        write(path,state)


def relocate(raw,shift):
    dx,dy=shift;ny,nx=raw.shape;result=np.full_like(raw,-.1)
    y0,y1=max(0,-dy),min(ny,ny-dy);x0,x1=max(0,-dx),min(nx,nx-dx)
    if y1>y0 and x1>x0:result[y0+dy:y1+dy,x0+dx:x1+dx]=raw[y0:y1,x0:x1]
    return result


def transport(field,motion):
    images,backward=extrapolation.get_method('semilagrangian')(field,motion*.3,1,outval=np.nan,
        return_displacement=True,n_iter=1,interp_order=1,map_coordinates_mode='constant')
    yy,xx=np.indices(field.shape);coordinates=np.stack([xx,yy])+backward
    valid=(coordinates[0]>=0)&(coordinates[0]<=field.shape[1]-1)&(coordinates[1]>=0)&(coordinates[1]<=field.shape[0]-1)
    return images[0],backward,valid


def rainfall_stats(observation):
    rain=observation['rain_mm_h'];dbr=observation['dbr'];valid=observation['available'];wet=valid&(rain>=1.)
    wet_values=dbr[wet]
    spectrum_field=dbr.copy();spectrum_field[~valid]=-.1
    try:_,spectrum=power_spectrum_1D(spectrum_field,15.)
    except (ValueError,RuntimeError):spectrum={}
    return dict(valid_fraction=float(valid.mean()),rain_fraction_full_domain=float(wet.mean()),rain_fraction_valid=float(wet.sum()/valid.sum()),
        wet_mean_dbr=float(wet_values.mean()) if len(wet_values) else None,wet_sd_dbr=float(wet_values.std()) if len(wet_values) else None,
        maximum_mm_h=float(np.nanmax(rain)),rain_mean_mm_h=float(np.nanmean(rain)),
        beta_1=spectrum.get('beta_1'),beta_2=spectrum.get('beta_2'),
        spectral_mask_policy='Declared missing pixels filled with canonical dry solely for full-domain descriptive spectrum; coverage retained separately')


def vector_stats(error):
    if not len(error):return dict(n=0,vector_mse=None,vector_rmse=None,bias=None,variance=None,p_gt2=None,p_gt5=None,p_gt10=None)
    norm=np.linalg.norm(error,axis=1)
    return dict(n=len(error),vector_mse=float(np.mean(norm**2)),vector_rmse=float(np.sqrt(np.mean(norm**2))),
        bias=error.mean(axis=0),variance=error.var(axis=0),p_gt2=float((norm>2).mean()),p_gt5=float((norm>5).mean()),p_gt10=float((norm>10).mean()),
        counts_gt=[int((norm>t).sum()) for t in [2,5,10]],norm_quantiles=np.quantile(norm,[.5,.9,.95,.99,1.]))


def score(before,after,backward,c,info,native_before,native_after,availability):
    arrays,record=measure(before['dbr'],after['dbr'],backward,c['lk_parameters'])
    # A single entry point enforces the direction for both experiments.
    if record['tracking_direction']!='backward':raise ValueError('Forward tracking is forbidden')
    populations={'tracked':np.ones(len(arrays['xy']),bool),'accepted':~arrays['outlier_mask'],'gaussian8':arrays['gaussian8_eligible'],'common_kernels':arrays['eligible']}
    scores={}
    for name,mask in populations.items():
        finite=mask&np.isfinite(arrays['predictions'][[0,3]]).all(axis=(0,2))&arrays['boundary_valid']&arrays['endpoint_valid']
        scores[name]=dict(total=vector_stats(arrays['velocity_m_s'][finite]-arrays['predictions'][0,finite]),
            residual=vector_stats(arrays['velocity_m_s'][finite]-arrays['predictions'][3,finite]))
    common=arrays['eligible']
    losses=[float(np.mean((arrays['velocity_m_s'][common]-p[common])**2)) for p in arrays['predictions']] if common.any() else [None]*7
    record.update(info,relative_times_minutes=dict(detection=0,tracking_target=-5),scores=scores,filter_losses=dict(zip(METHODS,losses)),
        rainfall_before=rainfall_stats(before),rainfall_after=rainfall_stats(after))
    arrays.update(before_dbr=before['dbr'],after_dbr=after['dbr'],rain_before_mm_h=before['rain_mm_h'],rain_after_mm_h=after['rain_mm_h'],
        internal_before_dbr=native_before,internal_after_dbr=native_after,backward_displacement=backward,declared_after_available=availability)
    return arrays,record


def generate_block(output,c,job,g,attempt):
    def observation(field,stage,available=None):
        try:return observe(field,available=available)
        except ObservationQAError as exc:raise ObservationQAError(f'{stage}: {exc}') from exc
    environment=next(e for e in c['environments'] if e['environment']==job['environment']);parameters=environment['rain_parameters']
    seeds=list(job['rain_seed']) if attempt==0 else np.random.SeedSequence([2026120201,job['environment'],job['block'],attempt]).generate_state(4).tolist()
    generated=gen_calibrated_stoch_field(StepsParameters(metadata={'experiment':'corrected_observation'},**parameters),250,250,1.,15.,0.,rng=np.random.default_rng(seeds),zerovalue=-.1)
    raw=generated.field.copy();unplaced=observation(raw,'initial_raw')
    _,placement=centre_rain(unplaced['dbr']);internal=relocate(raw,placement['shift_xy_pixels']);before=observation(internal,'initial_placed')
    if attempt==0 and not environment['replacement']:
        with np.load(job['e2_inputs'][0]['path']) as z:legacy_raw_equal=bool(np.array_equal(raw,z['raw_generator_dbr']))
    else:legacy_raw_equal=None
    pairs=[];base_info=dict(environment=job['environment'],block=job['block'],block_id=job['block_id'],attempt=attempt,
        replacement_environment=environment['replacement'],source_time_utc=environment['source_time_utc'])
    for source in job['e2_inputs']:
        if checksum(Path(source['path']))!=source['sha256']:raise ValueError('Parent E2 motion input changed')
        with np.load(source['path']) as z:motion=z['prescribed_velocity'].copy();oldmap=z['backward_displacement'].copy()
        later,backward,valid=transport(internal,motion)
        np.testing.assert_array_equal(backward,oldmap)
        after=observation(later,f'e2_beta{source["beta"]}_amp{source["amplitude"]}',available=valid)
        info=dict(base_info,experiment='e2',key=source['key'],beta=source['beta'],amplitude=source['amplitude'])
        arrays,record=score(before,after,backward,c,info,internal,later,valid)
        arrays.update(prescribed_velocity=motion,raw_generator_dbr=raw)
        pairs.append(('e2',source['key'],arrays,record))
    source=job['e5_motion_input']
    if checksum(Path(source['path']))!=source['sha256']:raise ValueError('Parent E5 motion input changed')
    with np.load(source['path']) as z:motion=z['prescribed_velocity'].copy();oldmap=z['backward_displacement'].copy()
    flow=motion*.3;coordinates=g.shared_utils.prepare_advection_coordinates(flow,2)
    band=g.filter_gaussian((250,250),7)
    innovation_seed=[2026112605,job['environment'],job['block'],17] if attempt==0 else [2026120205,job['environment'],job['block'],attempt]
    rng=np.random.default_rng(innovation_seed)
    base=StepsParameters(metadata={'experiment':'corrected_E5'},**parameters)
    innovations=[gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
    initial=g.decomposition_fft(before['dbr'],band,compute_stats=True,normalize=True)
    sequences={}
    for rate,minutes in c['rates'].items():
        params=g.parameters(parameters,minutes);history=[initial,initial];steps=[]
        for index,innovation in enumerate(innovations,1):
            previous=history[0]
            field,nxt=g.advance(history,flow,params,band,innovation,coordinates)
            observed=observation(field,f'e5_{rate}_update{index}') # validates without changing the history
            steps.append(dict(step=index,internal_sha256=sha256(field.tobytes()).hexdigest(),rainfall=rainfall_stats(observed)))
            history=[nxt,previous]
            if index==12:earlier=field.copy();earlier_obs=observed
        evolved=field.copy()
        control,backward,valid=transport(earlier,motion);np.testing.assert_array_equal(backward,oldmap)
        control_obs=observation(control,f'e5_{rate}_transport',available=valid)
        # Evolution output passes full-field QA before the common transport mask.
        evolution_available=observation(evolved,f'e5_{rate}_evolving_masked',available=valid)
        sequences[rate]=dict(corl_zero_minutes=minutes,lag1=params.lag_1,lag2=params.lag_2,updates=steps)
        for condition,late,late_obs in [('transport',control,control_obs),('evolving',evolved,evolution_available)]:
            key=f'{job["block_id"]}_b2.7_a0.75_{rate}_{condition}'
            info=dict(base_info,experiment='e5',key=key,beta=2.7,amplitude=.75,rate=rate,condition=condition,corl_zero_minutes=minutes)
            arrays,record=score(earlier_obs,late_obs,backward,c,info,earlier,late,valid)
            arrays.update(prescribed_velocity=motion,initial_observed_dbr=before['dbr'])
            pairs.append(('e5',key,arrays,record))
    audit=dict(attempt=attempt,rain_seed=seeds,innovation_seed=innovation_seed,placement=placement,
        generator_distance=generated.distance,generator_attempts=generated.attempts,generator_tolerance=generated.tolerance_achieved,
        initial_raw_equal_to_legacy=legacy_raw_equal,initial_rainfall=rainfall_stats(before),sequences=sequences)
    return pairs,audit


def run(output):
    c=json.loads((output/'experiment.json').read_text());g=load_e5(output,c);freeze(output,c,g);cv2.setNumThreads(1)
    with exclusive(output/'coordinator.lock'):
        for number,job in enumerate(c['jobs'],1):
            checkpoint=output/'blocks'/f'{job["block_id"]}.json'
            if checkpoint.exists():
                cp=json.loads(checkpoint.read_text())
                for name,expected in cp['files'].items():
                    if checksum(output/name)!=expected:raise ValueError('Committed block checksum mismatch')
                continue
            try:(pairs,audit),log=attempts(lambda attempt:generate_block(output,c,job,g,attempt),c['maximum_attempts'])
            except Exception as exc:
                write(output/'failure.json',dict(block=job['block_id'],error=str(exc)));raise
            for item in log:
                attempt=item['attempt']
                item['rain_seed']=job['rain_seed'] if attempt==0 else np.random.SeedSequence([2026120201,job['environment'],job['block'],attempt]).generate_state(4).tolist()
                item['innovation_seed']=[2026112605,job['environment'],job['block'],17] if attempt==0 else [2026120205,job['environment'],job['block'],attempt]
            file_hashes={}
            for experiment,key,arrays,record in pairs:
                path=output/'pairs'/experiment/f'{key}.npz';path.parent.mkdir(parents=True,exist_ok=True)
                save_npz(path,arrays);record['payload_sha256']=checksum(path)
                record_path=path.with_suffix('.json');write(record_path,record)
                file_hashes[str(path.relative_to(output))]=checksum(path);file_hashes[str(record_path.relative_to(output))]=checksum(record_path)
            write(checkpoint,dict(block_id=job['block_id'],attempt_log=log,generation=audit,files=file_hashes))
            print(f'{number}/12 {job["block_id"]}: committed 9 backward E2 + 6 backward E5 pairs; attempts={len(log)}',flush=True)
        write(output/'status.json',dict(complete=True,blocks=12,e2_pairs=108,e5_pairs=72,tracking_direction='t0 -> t-5'))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.output)
    else:run(args.output)


if __name__=='__main__':main()
