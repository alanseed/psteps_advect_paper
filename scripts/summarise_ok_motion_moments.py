#!/usr/bin/env python
"""Per-field component moments and pooled-field quartiles of archived OK grids."""
import csv
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import bson
import numpy as np


def main():
    source = Path.home() / 'data/alan/psteps_advect_data/runs/motion_reconstruction/syd_2025_matern_ok_motion_v1'
    output = Path(__file__).resolve().parents[1] / 'results' / (
        'ok_motion_moments_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
    output.mkdir(parents=True, exist_ok=False)
    manifest = json.loads((source / 'manifest.json').read_text())
    catalogue = (source / 'source_catalogue.bson').read_bytes()
    assert sha256(catalogue).hexdigest() == manifest['source_catalogue_sha256']
    columns = ['mean_u', 'mean_v', 'sd_u', 'sd_v']
    rows = []
    missing = 0
    docs = sorted(bson.decode_all(catalogue), key=lambda d: d['filename'])
    for i, doc in enumerate(docs):
        key = str(doc['_id'])
        checkpoint = json.loads((source / 'checkpoints' / (key + '.json')).read_text())
        if checkpoint['status'] == 'missing':
            missing += 1
            continue
        assert checkpoint['status'] == 'data'
        raw = (source / 'fields' / (key + '.npz')).read_bytes()
        assert sha256(raw).hexdigest() == checkpoint['field_sha256'], key
        with np.load(BytesIO(raw), allow_pickle=False) as arrays:
            field = arrays['oflow'].astype(float) * .01
        assert field.shape == (2, 250, 250) and np.isfinite(field).all(), key
        values = [*field.mean(axis=(1, 2)), *field.std(axis=(1, 2), ddof=0)]
        rows.append(dict(key=key, filename=doc['filename'],
                         storm_id=str(doc['metadata']['archive']['storm_id']),
                         **dict(zip(columns, map(float, values)))))
        if (i + 1) % 3000 == 0:
            print(f'{i + 1}/{len(docs)} records processed', flush=True)
    with (output / 'per_field.csv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(source=str(source),
        source_manifest_sha256=sha256((source / 'manifest.json').read_bytes()).hexdigest(),
        fields=len(rows), missing=missing, storms=len({r['storm_id'] for r in rows}),
        units='m/s', population_sd_ddof=0,
        weighting='Each available field has equal weight; numpy linear quartiles',
        probabilities=[.25, .5, .75],
        quartiles={c: np.quantile([r[c] for r in rows], [.25, .5, .75]).tolist() for c in columns})
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (output / 'analysis_source.py').write_bytes(Path(__file__).read_bytes())
    print(json.dumps(summary, indent=2), flush=True)
    print(f'Output: {output}', flush=True)


if __name__ == '__main__':
    main()
