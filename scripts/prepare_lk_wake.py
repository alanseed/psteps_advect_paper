"""Replay and extend the frozen E5 development sample in its original environment."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import cv2
import numpy as np

from check_lk_selection_stages import ARCHIVE, digest, read, replay
from lk_selection_features import case_name

BANK = ARCHIVE.parents[1] / 'lk_wake_update_v1'


def prepare(key):
    cv2.setNumThreads(1)
    env, block = key
    case = case_name(env,block)
    payload = BANK / (case+'.npz')
    record = payload.with_suffix('.input.json')
    hashes = [digest(Path(__file__)), digest(Path(__file__).with_name('check_lk_selection_stages.py')),
              digest(ARCHIVE/'experiment.json'), digest(ARCHIVE/'blocks'/(case.split('_b')[0]+'.json'))]
    if record.exists():
        data = read(record)
        if data['sources'] != hashes or digest(payload) != data['sha256']:
            raise ValueError(f'Stale replay: {case}')
        return case
    frames, backward, parent = replay(ARCHIVE,read(ARCHIVE/'experiment.json'),case,extra_updates=4)
    tmp = payload.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,rain=np.stack([f['rain_mm_h'] for f in frames[1:]]), backward=backward)
    tmp.replace(payload)
    record.write_text(json.dumps(dict(parent_sha256=parent,sources=hashes,sha256=digest(payload))))
    return case


if __name__ == '__main__':
    BANK.mkdir(exist_ok=True)
    with ProcessPoolExecutor(8) as pool:
        for case in pool.map(prepare,[(e,b) for b in range(12) for e in (0,2,4)]):
            print(case,flush=True)
