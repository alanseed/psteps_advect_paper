#!/usr/bin/env python
"""Verify that full-run resume checks all committed files without recomputation."""
import argparse
from pathlib import Path
import json
import os
import subprocess
import sys
from psteps_advect.corrected_pilots import write
from psteps_advect.e2_sources import checksum


def verify(root):
    status=json.loads((root/'status.json').read_text());assert status['complete']
    files={}
    checkpoints=list((root/'blocks').glob('*.json'));assert len(checkpoints)==192
    for path in checkpoints:
        checkpoint=json.loads(path.read_text());files[str(path.relative_to(root))]=checksum(path)
        files.update(checkpoint['files'])
    assert len(files)==17472
    before={name:(root/name).stat().st_mtime_ns for name in files}
    env=dict(os.environ,PYTHONPATH='src',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    result=subprocess.run([sys.executable,'-m','psteps_advect.corrected_main','run','--workers','6','--output',str(root)],capture_output=True,text=True,env=env,check=True)
    assert 'committed 9 E2' not in result.stdout
    assert result.stdout.count('verified existing')==192
    after={name:(root/name).stat().st_mtime_ns for name in files};assert before==after
    (root/'resume.log').write_text(result.stdout+result.stderr)
    write(root/'resume_verification.json',dict(passed=True,blocks_verified=192,files_verified=len(files),payload_and_record_hashes_checked_by_runner=True,modification_times_unchanged=True,no_blocks_recomputed=True,source_sha256=checksum(__file__)))
    print('Resume passed:',len(files),'unchanged files in 192 blocks',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);args=parser.parse_args();verify(args.archive)
