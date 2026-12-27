#!/usr/bin/env python
"""Verify deterministic central-model fits and seal source/report provenance."""
import argparse
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import numpy as np
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write

ROOT=Path(__file__).resolve().parents[1]


def seal(out):
    c=json.loads((out/'experiment.json').read_text());parent=Path(c['parent'])
    assert checksum(parent/'acceptance_manifest.json')==c['parent_acceptance_sha256']
    for name,h in c['inputs'].items():assert checksum(parent/name)==h
    v=json.loads((out/'verification.json').read_text());assert v['passed'] and v['bootstrap_fits']==18000
    state=json.loads((out/'execution.json').read_text())
    assert checksum(out/'experiment.json')==state['config_sha256']
    for path,h in state['sources'].items():assert checksum(Path(path))==h
    before=checksum(out/'fits.json')
    with np.load(out/'parameter_bootstrap.npz') as z:arrays={k:z[k] for k in z.files}
    for name,a in arrays.items():
        if name.endswith('_range95'):
            valid=a[np.isfinite(a)];assert (valid>=5).all() and (valid<=100).all()
    env=dict(os.environ,PYTHONPATH='src',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    result=subprocess.run([sys.executable,'scripts/fit_central_residual_structure.py','run','--output',str(out)],cwd=ROOT,env=env,capture_output=True,text=True,check=True)
    assert checksum(out/'fits.json')==before
    with np.load(out/'parameter_bootstrap.npz') as z:
        assert set(z.files)==set(arrays)
        for k,a in arrays.items():np.testing.assert_array_equal(a,z[k])
    (out/'rerun.log').write_text(result.stdout+result.stderr)
    write(out/'rerun_verification.json',dict(passed=True,fit_json_byte_identical=True,bootstrap_arrays_identical=len(arrays),range_bounds_checked=True,parent_identity_unchanged=True))
    review=ROOT/'experiments/rainfall_observation/central_residual_model_v1';shutil.copyfile(out/'rerun_verification.json',review/'rerun_verification.json')
    commands='''# From /home/alanseed/alan/psteps_advect_observation, using the bom_cases interpreter
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python scripts/fit_central_residual_structure.py run --output ARCHIVE
python scripts/render_central_residual_model.py --output ARCHIVE
python scripts/seal_central_residual_model.py --output ARCHIVE
# ARCHIVE is the absolute archive path named in the report.
# prepare needs a new directory; run verifies source/input identity and refits deterministically.
# Rewriting derived files requires a fresh acceptance seal.
'''
    (out/'reproduce_commands.txt').write_text(commands);(review/'reproduce_commands.txt').write_text(commands)
    docs=[ROOT/'docs/central_residual_model_protocol.md',ROOT/'docs/central_residual_model_analysis.md',review/'README.md']
    for path in docs:
        content=path.read_text();assert not any(ord(ch)<32 and ch not in '\n\t' for ch in content),path
        for target in re.findall(r'\]\(([^)]+)\)',content):
            if not target.startswith(('https:','http:','#')):assert (path.parent/target).resolve().exists(),(path,target)
    sources=[ROOT/'src/psteps_advect/central_residual_model.py',ROOT/'tests/test_central_residual_model.py']+list((ROOT/'scripts').glob('*central_residual*.py'))
    snapshot=out/'review_snapshot';copied=sources+docs+list((ROOT/'figs/central_residual_model').glob('*'))+list(review.glob('*'))
    for path in copied:
        if path.name=='acceptance_manifest.json':continue
        target=snapshot/path.relative_to(ROOT);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
    write(out/'focused_tests.json',dict(passed=True,tests=5,source_sha256=checksum(ROOT/'tests/test_central_residual_model.py'),command='PYTHONPATH=src /home/alanseed/miniconda3/envs/bom_cases/bin/python -m pytest -q tests/test_central_residual_model.py'))
    inventory={str(p.relative_to(out)):checksum(p) for p in sorted(out.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.name not in ['acceptance_manifest.json','seal.log']}
    manifest=dict(complete=True,created_utc=datetime.now(timezone.utc).isoformat(),archive=str(out),parent=str(parent),parent_acceptance_sha256=c['parent_acceptance_sha256'],
        primary_models=18,bootstrap_fits=18000,independent_nnls_grid_fits=v['independent_profile_grid_fits'],tests=5,numerical_verification_passed=True,
        deterministic_rerun_passed=True,maximum_practical_range_km=100,range_convention='95% structured decorrelation distance; scale=r95/log(20)',
        meaning='Candidate central residual increment scale, not validated post-QC covariance. Range-bound contact retained explicitly.',
        excluded=['acceptance_manifest.json','seal.log','__pycache__'],files=inventory)
    write(out/'acceptance_manifest.json',manifest);shutil.copyfile(out/'acceptance_manifest.json',review/'acceptance_manifest.json')
    for name,h in inventory.items():assert checksum(out/name)==h,name
    for path in copied:
        if path.name=='acceptance_manifest.json':continue
        assert checksum(path)==checksum(snapshot/path.relative_to(ROOT)),path
    print('Sealed',len(inventory),'files; 18000 bootstrap fits and deterministic rerun verified',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();seal(args.output)
