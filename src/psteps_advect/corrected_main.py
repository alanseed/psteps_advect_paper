"""Full corrected E2/E5 reanalysis, retaining the verified pilot numerics."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import json
from pathlib import Path
import shutil

import cv2
import numpy as np
from .corrected_pilots import *
from . import corrected_pilots as pilot

PILOT=RUNS/'paper/rainfall_observation/corrected_pilots_v2'


def prepare_main(output):
    output.mkdir(parents=True,exist_ok=False)
    accepted=json.loads((PILOT/'acceptance_manifest.json').read_text())
    for name,expected in accepted['files'].items():
        if checksum(PILOT/name)!=expected:raise ValueError('Accepted pilot archive changed: '+name)
    c=json.loads((PILOT/'experiment.json').read_text())
    c2=json.loads((PARENT2/'experiment.json').read_text());c5=json.loads((PARENT5/'experiment.json').read_text())
    assert c2['jobs']==c5['jobs'] and len(c2['jobs'])==192
    jobs=[]
    for job in c2['jobs']:
        inputs={}
        for experiment,parent,betas,amps in [('e2',PARENT2,c2['betas'],c2['amplitudes']),('e5',PARENT5,c5['betas'],c5['amplitudes'])]:
            rows=[]
            for beta in betas:
                for amplitude in amps:
                    key=f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amplitude:.2f}'
                    path=parent/'pairs'/(key+('_slow_transport' if experiment=='e5' else '')+'.npz')
                    record=json.loads(path.with_suffix('.json').read_text())
                    if checksum(path)!=record['payload_sha256']:raise ValueError('Parent payload changed: '+str(path))
                    rows.append(dict(key=key,path=str(path),sha256=record['payload_sha256'],beta=beta,amplitude=amplitude))
            inputs[experiment]=rows
        jobs.append(dict(job,block_id=f'e{job["environment"]}_m{job["block"]:03d}',e2_inputs=inputs['e2'],e5_inputs=inputs['e5']))
    for name in ['frozen_e5_evolution.py','screen_candidates.json','parent_e2_experiment.json','parent_e5_experiment.json']+[f'field_environment_{i}.bson' for i in range(6)]:
        shutil.copyfile(PILOT/name,output/name)
    c.update(schema=2,stage='main',created_utc=datetime.now(timezone.utc).isoformat(),jobs=jobs,independent_blocks=192,e2_pairs=1728,e5_pairs=6912,
        e5_betas=c5['betas'],e5_amplitudes=c5['amplitudes'],pilot=str(PILOT),pilot_acceptance_sha256=checksum(PILOT/'acceptance_manifest.json'),
        user_fidelity_review='Known rain-fraction bias and native spectral calibration limits reviewed and accepted 2026-12-01. No input inflation or additional seed selection.',
        inference='Full original 192-block designs; E2 development/transfer split retained. All E5 motion/rate conditions paired within blocks. Fixed six environments, not storm-population inference.',
        transaction='Block checkpoint publishes 9 E2 and 36 E5 pairs; incomplete blocks recompute deterministically. No pilot payloads copied into main results.')
    write(output/'experiment.json',c)
    print('Prepared 192 blocks: 1728 E2 + 6912 E5 pairs',flush=True)


def freeze_main(output,c,g):
    pilot.freeze(output,c,g)
    from . import e2_analysis
    paths=[Path(__file__).resolve(),Path(e2_analysis.__file__).resolve()]
    state={str(p):checksum(p) for p in paths}
    path=output/'main_sources.json'
    if path.exists():
        if json.loads(path.read_text())!=state:raise ValueError('Full-run implementation changed')
    else:
        write(path,state)
        for p in paths:shutil.copyfile(p,output/'frozen_source'/('main_'+p.name))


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
    innovation_seed=[2026112605,job['environment'],job['block'],17] if attempt==0 else [2026120205,job['environment'],job['block'],attempt]
    rng=np.random.default_rng(innovation_seed)
    base=StepsParameters(metadata={'experiment':'corrected_E5'},**parameters)
    innovations=[gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
    sequences={}
    for source in job['e5_inputs']:
        if checksum(Path(source['path']))!=source['sha256']:raise ValueError('Parent E5 motion input changed')
        with np.load(source['path']) as z:motion=z['prescribed_velocity'].copy();oldmap=z['backward_displacement'].copy()
        flow=motion*.3;coordinates=g.shared_utils.prepare_advection_coordinates(flow,2)
        band=g.filter_gaussian((250,250),7)
        initial=g.decomposition_fft(before['dbr'],band,compute_stats=True,normalize=True)
        for rate,minutes in c['rates'].items():
            params=g.parameters(parameters,minutes);history=[initial,initial];steps=[]
            for index,innovation in enumerate(innovations,1):
                previous=history[0]
                field,nxt=g.advance(history,flow,params,band,innovation,coordinates)
                observed=observation(field,f'e5_{source["key"]}_{rate}_update{index}') # validates without changing the history
                steps.append(dict(step=index,internal_sha256=sha256(field.tobytes()).hexdigest(),rainfall=rainfall_stats(observed)))
                history=[nxt,previous]
                if index==12:earlier=field.copy();earlier_obs=observed
            evolved=field.copy()
            control,backward,valid=transport(earlier,motion);np.testing.assert_array_equal(backward,oldmap)
            control_obs=observation(control,f'e5_{rate}_transport',available=valid)
            # Evolution output passes full-field QA before the common transport mask.
            evolution_available=observation(evolved,f'e5_{rate}_evolving_masked',available=valid)
            sequences[source['key']+'_'+rate]=dict(corl_zero_minutes=minutes,lag1=params.lag_1,lag2=params.lag_2,updates=steps)
            for condition,late,late_obs in [('transport',control,control_obs),('evolving',evolved,evolution_available)]:
                key=f'{source["key"]}_{rate}_{condition}'
                info=dict(base_info,experiment='e5',key=key,beta=source['beta'],amplitude=source['amplitude'],rate=rate,condition=condition,corl_zero_minutes=minutes)
                arrays,record=score(earlier_obs,late_obs,backward,c,info,earlier,late,valid)
                arrays.update(prescribed_velocity=motion,initial_observed_dbr=before['dbr'])
                pairs.append(('e5',key,arrays,record))
    audit=dict(attempt=attempt,rain_seed=seeds,innovation_seed=innovation_seed,placement=placement,
        generator_distance=generated.distance,generator_attempts=generated.attempts,generator_tolerance=generated.tolerance_achieved,
        initial_raw_equal_to_legacy=legacy_raw_equal,initial_rainfall=rainfall_stats(before),sequences=sequences)
    return pairs,audit


def one_block(arguments):
    output,c,job=arguments;output=Path(output);cv2.setNumThreads(1)
    g=load_e5(output,c)
    cp=output/'blocks'/f'{job["block_id"]}.json'
    if cp.exists():
        saved=json.loads(cp.read_text())
        for name,expected in saved['files'].items():
            if checksum(output/name)!=expected:raise ValueError('Committed block changed')
        return job['block_id'],True
    (pairs,audit),log=attempts(lambda attempt:generate_block(output,c,job,g,attempt),c['maximum_attempts'])
    for item in log:
        attempt=item['attempt']
        item['rain_seed']=job['rain_seed'] if attempt==0 else np.random.SeedSequence([2026120201,job['environment'],job['block'],attempt]).generate_state(4).tolist()
        item['innovation_seed']=[2026112605,job['environment'],job['block'],17] if attempt==0 else [2026120205,job['environment'],job['block'],attempt]
    hashes={}
    assert len(pairs)==45
    for experiment,key,arrays,record in pairs:
        path=output/'pairs'/experiment/f'{key}.npz';path.parent.mkdir(parents=True,exist_ok=True)
        save_npz(path,arrays);record['payload_sha256']=checksum(path);write(path.with_suffix('.json'),record)
        hashes[str(path.relative_to(output))]=checksum(path);hashes[str(path.with_suffix('.json').relative_to(output))]=checksum(path.with_suffix('.json'))
    write(cp,dict(block_id=job['block_id'],attempt_log=log,generation=audit,files=hashes))
    return job['block_id'],False


def run_main(output,workers):
    c=json.loads((output/'experiment.json').read_text());g=load_e5(output,c);freeze_main(output,c,g)
    with exclusive(output/'coordinator.lock'):
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures={pool.submit(one_block,(str(output),c,j)):j for j in c['jobs']}
            for n,future in enumerate(as_completed(futures),1):
                job=futures[future]
                try:block,resumed=future.result()
                except Exception as exc:
                    write(output/'failure.json',dict(block=job['block_id'],error=str(exc)));raise
                write(output/'status.json',dict(complete=False,blocks_committed=n,blocks_expected=192,last_block=block))
                print(f'{n}/192 {block}: {"verified existing" if resumed else "committed 9 E2 + 36 E5"}',flush=True)
        write(output/'status.json',dict(complete=True,blocks=192,e2_pairs=1728,e5_pairs=6912,tracking_direction='t0 -> t-5'))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    if args.action=='prepare':prepare_main(args.output)
    else:run_main(args.output,args.workers)


if __name__=='__main__':main()
