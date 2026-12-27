#!/usr/bin/env python
"""Seal completed corrected reanalysis with provenance and review snapshots."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path
import re
import shutil
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write


def seal(a,root):
    c=json.loads((a/'experiment.json').read_text());v=json.loads((a/'verification.json').read_text());s=json.loads((a/'status.json').read_text())
    assert v['passed'] and s['complete'] and s['blocks']==192
    independent=json.loads((a/'independent_analysis_verification.json').read_text());resume=json.loads((a/'resume_verification.json').read_text())
    assert independent['passed'] and resume['passed'] and resume['files_verified']==17472
    assert json.loads((a/'analysis_coordinator_status.json').read_text())['complete']
    expected=set()
    for job in c['jobs']:
        for source in job['e2_inputs']:expected.add('pairs/e2/'+source['key']+'.npz')
        for source in job['e5_inputs']:
            for rate in c['rates']:
                for condition in ['transport','evolving']:expected.add('pairs/e5/'+source['key']+'_'+rate+'_'+condition+'.npz')
    actual={str(p.relative_to(a)) for p in (a/'pairs').rglob('*.npz')};assert actual==expected and len(actual)==8640
    pair_hashes={}
    for path in sorted((a/'blocks').glob('*.json')):
        cp=json.loads(path.read_text());assert len(cp['files'])==90
        pair_hashes.update(cp['files'])
    assert set(pair_hashes)==actual|{p[:-4]+'.json' for p in actual}
    for name in ['execution.json','main_sources.json']:
        state=json.loads((a/name).read_text());paths=state['sources'] if name=='execution.json' else state
        for p,h in paths.items():assert checksum(Path(p))==h
    assert checksum(a/'verification_source.py')==v['source_sha256']
    review=root/'experiments/rainfall_observation/corrected_main_v1'
    for name in ['resume_verification.json','independent_analysis_verification.json','analysis_coordinator_status.json']:
        shutil.copyfile(a/name,review/name)
    commands='''# From /home/alanseed/alan/psteps_advect_observation with the bom_cases interpreter
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python -m psteps_advect.corrected_main run --workers 6 --output ARCHIVE
python scripts/report_corrected_main.py audit --workers 2 --archive ARCHIVE
python scripts/report_corrected_main.py e2 --archive ARCHIVE
python scripts/report_corrected_main.py e5 --archive ARCHIVE
python scripts/verify_corrected_main_analysis.py --archive ARCHIVE
python scripts/write_corrected_main_reports.py --archive ARCHIVE
python scripts/verify_corrected_main_resume.py --archive ARCHIVE
python scripts/seal_corrected_main.py --archive ARCHIVE

# Replace ARCHIVE with the frozen archive path in experiment.json.
# Numerical run resumes completed blocks after checksum validation.
# The E2 development model is immutable; existing final analysis is reused.
# Audit/summary/report commands rewrite derived products and need a new seal.
# To create a new run, use prepare --output NEW_PATH with original parents present.
'''
    (a/'reproduce_commands.txt').write_text(commands);(review/'reproduce_commands.txt').write_text(commands)
    report_files=[root/'docs/corrected_rainfall_full_reanalysis_protocol.md',root/'docs/e2_corrected_full_reanalysis.md',root/'docs/e5_corrected_full_reanalysis.md']
    for p in report_files+[review/'README.md']:
        for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if not link.startswith(('http:','https:','#')):assert (p.parent/link).resolve().exists(),(p,link)
    sources=[root/'src/psteps_advect/corrected_main.py']+list((root/'scripts').glob('*corrected_main*.py'))
    copies=sources+report_files+list((root/'figs/corrected_observation_main').glob('*'))+list(review.glob('*'))
    for p in copies:
        if p.name=='acceptance_manifest.json':continue
        q=a/'review_snapshot'/p.relative_to(root);q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
    # All large pair hashes have been read independently during full audit and
    # read again by the no-recomputation resume. Hash remaining products afresh.
    inventory=dict(pair_hashes)
    for p in sorted(a.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.name in ['acceptance_manifest.json','coordinator.lock']:continue
        name=str(p.relative_to(a))
        if name not in inventory:inventory[name]=checksum(p)
    model=json.loads((a/'e2_analysis/analysis/summary.json').read_text())
    acceptance=dict(created_utc=datetime.now(timezone.utc).isoformat(),complete=True,scope='Full corrected E2 and E5 reanalysis, review reports and figures',branch='experiment/rainfall-observations',base_commit='32bcb3d',archive=str(a),blocks=192,e2_pairs=1728,e5_pairs=6912,tracking='t0 -> t-5 in both experiments',numerical_audit_passed=True,analysis_independently_checked=True,resume_unchanged_files=17472,focused_tests=22,
        e2_vector_outcome=model['vector_outcome'],e2_joint_vector_spatial_outcome=model['outcome'],
        generator_review=c['user_fidelity_review'],input_rain_fraction_inflated=False,
        provenance_note='Pair payload and record hashes independently read during numerical audit and again on resume; remaining files hashed at closure. Symlinked E2 analysis input directory references the same pair bank and is not duplicated.',
        files=inventory)
    write(a/'acceptance_manifest.json',acceptance);shutil.copyfile(a/'acceptance_manifest.json',review/'acceptance_manifest.json')
    for p in copies:
        if p.name=='acceptance_manifest.json':continue
        assert checksum(p)==checksum(a/'review_snapshot'/p.relative_to(root)),p
    print('Sealed',len(inventory),'files; 192 blocks / 8640 pairs; numerical and analysis verification passed',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);args=parser.parse_args();seal(args.archive,args.root)
