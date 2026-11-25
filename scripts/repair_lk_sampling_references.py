#!/usr/bin/env python3
"""Extend only unconverged fixed-point references in missing member checkpoints.

The original frozen solver is used first. Existing converged outputs are
unchanged; only points failing its tolerance receive additional iterations.
Do not run on an actively executing member: the coordinator must have finished.
"""
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import argparse
import json
import shutil
import numpy as np
from psteps_advect import lk_sampling_attribution as experiment
from psteps_advect.synthetic_lk import forward_displacement,sample
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable

EXTENSIONS=[]

def extended_displacement(backward,xy,tolerance=1e-4):
    displacement,residual=forward_displacement(backward,xy,tolerance)
    bad=np.flatnonzero(residual>=tolerance)
    if not len(bad):return displacement,residual
    initial_max=float(residual[bad].max())
    destination=xy[bad]+displacement[bad]
    for iteration in range(2000):
        error=destination+sample(backward,destination)-xy[bad]
        if np.max(abs(error),initial=0)<tolerance:break
        destination-=.7*error
    displacement[bad]=destination-xy[bad]
    residual[bad]=np.max(abs(destination+sample(backward,destination)-xy[bad]),axis=1)
    if np.any(residual>=tolerance):raise ValueError('Extended transport reference did not converge')
    EXTENSIONS.append(dict(input_points=len(xy),extended_points=len(bad),initial_max_residual=initial_max,
                           additional_iterations=iteration,final_max_residual=float(residual.max())))
    return displacement,residual


def repair_one(arguments):
    out,config,beta,member,identity=arguments
    experiment.forward_displacement=extended_displacement
    EXTENSIONS.clear()
    key=experiment.generate((str(out),config,beta,member))
    path=out/'members'/f'{key}.json'
    report=json.loads(path.read_text());report['reference_extension']=dict(identity=identity,extensions=EXTENSIONS.copy())
    atomic_json(path,report)
    return key


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,default=experiment.ARCHIVE)
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args();out=args.archive;config=json.loads((out/'experiment.json').read_text())
    source=Path(__file__);manifest=out/'reference_extension.json'
    identity=dict(source_sha256=sha256(source.read_bytes()).hexdigest(),policy='Original100iterations then at most2000additional relaxed fixed-point updates only at unconverged points; tolerance remains1e-4pixel; no seed changes/redraws.')
    if manifest.exists():
        previous=json.loads(manifest.read_text())
        if previous['identity']!=identity:raise ValueError('Reference-extension identity changed')
        repaired=previous['repaired']
    else:repaired=[]
    atomic_json(manifest,dict(identity=identity,repaired=repaired));shutil.copy2(source,out/'source'/source.name)
    missing=[]
    for beta in config['betas']:
        for member in range(config['members']):
            key=f'b{beta:.1f}_m{member:03d}';path=out/'members'/f'{key}.json'
            if path.exists():continue
            print(f'Repairing missing reference {key}',flush=True)
            missing.append((out,config,beta,member,identity))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(repair_one,job) for job in missing]):
            repaired.append(future.result())
            atomic_json(manifest,dict(identity=identity,repaired=repaired))
    experiment.analyse(out)

if __name__=='__main__':main()
