"""Recreate Supplementary Figure 6 from the archived July inputs and radar case."""
from datetime import datetime
from hashlib import sha256
from io import BytesIO
import json

import gridfs
from pysteps_param import get_db

import numpy as np

from july_synthetic_diagnostics import OUT, STORM, member
from plot_july_synthetic_supplement import maps


def main():
    original = OUT.with_name('july_circulation_supplement_v1')
    revised = OUT.with_name('july_circulation_matern_sparse_maps_v1')
    revised.mkdir(exist_ok=True)
    case = json.loads((original / 'inputs.json').read_text())
    db = get_db(target_db='BOM').client.BOM_advection
    pair = db.pairs.find_one(dict(run_id='syd_2025_fixed_lk_v1', storm_id=STORM,
                                  valid_time=datetime.fromisoformat(case['time_utc'])))
    assert pair['actual_interval_seconds'] == 300 and pair['outcome'] == 'vectors'
    raw = gridfs.GridFS(db, collection='sparse_oflow').get(pair['payload_id']).read()
    assert sha256(raw).hexdigest() == pair['payload_sha256']
    with np.load(BytesIO(raw)) as data:
        uv = data['velocity_m_s'][~data['outlier_mask']].astype(float)
    assert uv.shape == (pair['counts']['accepted'], 2) and np.isfinite(uv).all()
    case.update(mean=uv.mean(axis=0).tolist(), sd=uv.std(axis=0).tolist(),
                accepted_forward_vectors=len(uv), payload_sha256=pair['payload_sha256'])
    (revised / 'inputs.json').write_text(json.dumps(case, indent=2))
    selection = json.loads((original / 'selection.json').read_text())
    loop = next(row['best'] for row in selection if row['time'] == case['time_utc'])
    ensemble = []
    for i in range(2):
        member((i, case['parameters'], case['mean'], case['sd'], case['lag_minutes']),
               matern=True, directory=revised)
        with np.load(revised / f'member_{i:02}.npz') as data:
            ensemble.append(dict(data))
    with np.load(original / 'radar.npz') as radar:
        maps(radar, ensemble, case, 'supp_figure_july_circulation_matern_', loop, matern=True)


if __name__ == '__main__':
    main()
