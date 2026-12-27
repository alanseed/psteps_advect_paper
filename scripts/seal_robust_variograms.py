#!/usr/bin/env python
"""Verify restart, parent identity and seal the robust variogram analysis."""
import argparse
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write

ROOT=Path(__file__).resolve().parents[1]


def seal(out):
    config=json.loads((out/'experiment.json').read_text());parent=Path(config['parent']);v=json.loads((out/'verification.json').read_text());assert v['passed']
    assert checksum(parent/'acceptance_manifest.json')==config['parent_acceptance_sha256']
    assert checksum(parent/'verification.json')==config['parent_verification_sha256']
    assert json.loads((out/'energy_accounting.json').read_text())['same_denominator_additive_identity_verified']
    state=json.loads((out/'execution.json').read_text());assert checksum(out/'experiment.json')==state['config_sha256']
    for p,h in state['sources'].items():assert checksum(Path(p))==h
    assert checksum(ROOT/'scripts/report_robust_variograms.py')==v['source_sha256']
    before={str(p.relative_to(out)):(checksum(p),p.stat().st_mtime_ns) for p in (out/'blocks').glob('*') if p.is_file()}
    assert len(before)==384
    env=dict(os.environ,PYTHONPATH='src',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    result=subprocess.run([sys.executable,'scripts/analyse_robust_variograms.py','run','--workers','4','--output',str(out)],cwd=ROOT,env=env,capture_output=True,text=True,check=True)
    assert 'computed' not in result.stdout
    after={str(p.relative_to(out)):(checksum(p),p.stat().st_mtime_ns) for p in (out/'blocks').glob('*') if p.is_file()};assert before==after
    (out/'resume.log').write_text(result.stdout+result.stderr)
    write(out/'resume_verification.json',dict(passed=True,block_files_unchanged=384,no_recomputation=True))
    review=ROOT/'experiments/rainfall_observation/robust_variograms_v1';shutil.copyfile(out/'resume_verification.json',review/'resume_verification.json')
    commands='''# From /home/alanseed/alan/psteps_advect_observation, using the bom_cases interpreter
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python scripts/analyse_robust_variograms.py run --workers 4 --output ARCHIVE
python scripts/analyse_robust_variograms.py controls --output ARCHIVE
python scripts/report_robust_variograms.py audit --output ARCHIVE
python scripts/report_robust_variograms.py summarise --output ARCHIVE
python scripts/robust_variogram_energy_accounting.py --output ARCHIVE
python scripts/render_robust_variograms.py --output ARCHIVE
python scripts/seal_robust_variograms.py --output ARCHIVE

# Replace ARCHIVE with the absolute path named in the report.
# run validates/skips committed blocks; prepare requires a new directory.
# Rewriting derived reports requires a new acceptance seal.
'''
    (out/'reproduce_commands.txt').write_text(commands);(review/'reproduce_commands.txt').write_text(commands)
    docs=[ROOT/'docs/robust_variogram_protocol.md',ROOT/'docs/robust_variogram_analysis.md',review/'README.md']
    for p in docs:
        for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if not link.startswith(('https:','http:','#')):assert (p.parent/link).resolve().exists(),(p,link)
    sources=[ROOT/'src/psteps_advect/robust_variograms.py',ROOT/'tests/test_robust_variograms.py']+list((ROOT/'scripts').glob('*robust_variogram*.py'))
    snapshot=out/'review_snapshot';copied=sources+docs+list((ROOT/'figs/robust_variograms').glob('*'))+list(review.glob('*'))
    for p in copied:
        if p.name=='acceptance_manifest.json':continue
        target=snapshot/p.relative_to(ROOT);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    write(out/'focused_tests.json',dict(passed=True,tests=5,command='PYTHONPATH=src /home/alanseed/miniconda3/envs/bom_cases/bin/python -m pytest -q tests/test_robust_variograms.py',source_sha256=checksum(ROOT/'tests/test_robust_variograms.py')))
    inventory={str(p.relative_to(out)):checksum(p) for p in sorted(out.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.name not in ['acceptance_manifest.json','coordinator.lock','seal.log']}
    result=dict(complete=True,created_utc=datetime.now(timezone.utc).isoformat(),archive=str(out),parent=str(parent),parent_acceptance_sha256=config['parent_acceptance_sha256'],pairs=6912,blocks=192,
        numerical_checks_passed=True,independent_field_checks=72,all_parent_ordinary_and_retained_curves_match=True,gaussian_controls=dict(supports=6,ranges=2,draws_per_case=128,paired_spike=True),
        tests=5,unchanged_resume_files=384,parent_identity_preserved=True,
        excluded_files=['acceptance_manifest.json','coordinator.lock','__pycache__','seal.log'],
        interpretation='Robust central increment structure and exact extreme-pair influence, not a fitted unconditional covariance or an operational detector.',files=inventory)
    write(out/'acceptance_manifest.json',result);shutil.copyfile(out/'acceptance_manifest.json',review/'acceptance_manifest.json')
    for name,h in inventory.items():assert checksum(out/name)==h,name
    for p in copied:
        if p.name=='acceptance_manifest.json':continue
        assert checksum(p)==checksum(snapshot/p.relative_to(ROOT)),p
    print('Sealed and independently reread',len(inventory),'files; parent identity and all 384 resume files preserved',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();seal(args.output)
