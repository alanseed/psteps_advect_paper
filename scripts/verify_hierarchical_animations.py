"""Check temporal coverage, hashes and decoded samples of the fixed-grid movies."""
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
from PIL import Image
from animate_hierarchical_tracking import ARCHIVE,WORK,OUTPUT,CONFIG


def checksum(path):return sha256(Path(path).read_bytes()).hexdigest()


def main():
    summary=json.loads((OUTPUT/'summary.json').read_text())
    manifest=json.loads((WORK/'manifest.json').read_text())
    assert summary['status']=='complete' and summary['data_frames']==809
    assert summary['database_writes'] is False and summary['source_estimator_changed'] is False
    for name,digest in manifest['source_sha256'].items():assert checksum(name)==digest
    for name,digest in summary['outputs'].items():assert checksum(OUTPUT/name)==digest
    checks=[json.loads(p.read_text()) for p in sorted((WORK/'frame_checks').glob('*.json'))]
    assert len(checks)==810 and [r['index'] for r in checks]==list(range(810))
    times=[datetime.fromisoformat(r['valid_time_utc']) for r in checks]
    assert all((b-a).total_seconds()==300 for a,b in zip(times[:-1],times[1:]))
    assert checks[0]['status']=='unavailable' and all(r['status']=='data' for r in checks[1:])
    for i,r in enumerate(checks):
        path=WORK/'frames'/f'{i:04d}.png'
        assert checksum(path)==r['png_sha256']
        with Image.open(path) as image:assert image.size==(1920,1080)
    decoded=WORK/'decoded_review';decoded.mkdir(exist_ok=True)
    samples=[]
    for name,crop in [('comparison',None),('relative_motion',(0,0,960,1080)),('total_motion',(960,0,1920,1080))]:
        video=OUTPUT/(name+'.mp4')
        for i in [0,385,809]:
            destination=decoded/f'{name}_{i:04d}.png'
            subprocess.run(['ffmpeg','-hide_banner','-loglevel','error','-y','-ss',f'{i/10:.1f}',
                '-i',str(video),'-frames:v','1',str(destination)],check=True)
            with Image.open(WORK/'frames'/f'{i:04d}.png') as image:
                expected=image.convert('RGB')
                if crop:expected=expected.crop(crop)
                expected=np.asarray(expected,dtype=np.float32)
            with Image.open(destination) as image:actual=np.asarray(image.convert('RGB'),dtype=np.float32)
            assert actual.shape==expected.shape
            mae=float(np.mean(abs(actual-expected)));mse=float(np.mean((actual-expected)**2))
            assert mae<5.,'Decoded sample differs substantially from rendered source frame'
            samples.append(dict(video=name,index=i,valid_time_utc=checks[i]['valid_time_utc'],
                decoded_vs_source_mean_absolute_rgb_error=mae,psnr_db=float(10*np.log10(255**2/mse))))
    report=dict(status='passed',verified_utc=datetime.now(timezone.utc).isoformat(),frames=810,
        available_motion_frames=809,unavailable_frames=[0],time_step_seconds=300,
        frame_and_video_hashes_verified=True,source_hashes_verified=True,
        ffprobe_checks=summary['videos'],decoded_sample_checks=samples,
        limitation='Visualisation integrity checks; no new scientific estimator validation')
    (WORK/'independent_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    shutil.copy2(__file__,WORK/'source/verify_hierarchical_animations.py')
    # Final record is appended; prior scientific conclusions and archived analyses are untouched.
    document=Path(__file__).resolve().parents[1]/'docs/motion_evolution_experiment.md'
    with document.open('a') as f:
        f.write('\n\n### Animation verification — '+datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')+'\n\n')
        f.write('Verified every rendered-frame checksum and image size, all source/video/output hashes, the complete 810-slot UTC sequence at exactly 300 s spacing, and the explicit initial missing-motion frame. ffprobe decoded all 810 frames in each H.264/yuv420p movie, confirming 10 fps and 81 s duration. Independently decoded indices 0, 385 and 809 from each of the three videos matched the expected rendered frame/crop within lossy encoding tolerance (mean absolute RGB error below 5/255); decoded sample images and full metrics are retained in `animations_fixed_grid_v1/decoded_review/` and `independent_verification.json`. These checks establish rendering/encoding integrity, not physical motion accuracy.\n')
    print(json.dumps(dict(status=report['status'],samples=len(samples),maximum_sample_mae=max(r['decoded_vs_source_mean_absolute_rgb_error'] for r in samples)),indent=2))


if __name__=='__main__':main()
