#!/usr/bin/env python
"""Copy E2 rainfall sources and freeze the agreed OK-grid motion settings."""
import argparse
import csv
import json
from pathlib import Path
import shutil

import numpy as np

from psteps_advect.cases_io import atomic_json
from psteps_advect.e2_sources import checksum
from psteps_advect.provenance import ensure_writable


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', type=Path, required=True)
    parser.add_argument('--moments', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--config', type=Path, default=Path(__file__).resolve().parents[1]/'configs/experiments/e2_ok_motion_v1.json')
    args = parser.parse_args()
    ensure_writable(args.output)
    settings = json.loads(args.config.read_text())
    source = json.loads((args.parent/'inventory.json').read_text())
    assert checksum(args.parent/'source_documents.bson') == source['source_documents_sha256']
    moments = json.loads((args.moments/'summary.json').read_text())
    with (args.moments/'per_field.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == moments['fields'] and len({r['storm_id'] for r in rows}) == moments['storms'] == 107
    for key, expected in moments['quartiles'].items():
        np.testing.assert_allclose(np.quantile([float(r[key]) for r in rows], [.25,.5,.75]), expected, rtol=0, atol=1e-12)
    args.output.mkdir(parents=True, exist_ok=False)
    for name in ['source_documents.bson', 'candidates.json']:
        shutil.copyfile(args.parent/name, args.output/name)
    for name in ['summary.json', 'per_field.csv', 'analysis_source.py']:
        shutil.copyfile(args.moments/name, args.output/('ok_moments_'+name))
    shutil.copyfile(args.config, args.output/'motion_settings.json')
    shutil.copyfile(__file__, args.output/'prepare_inventory_source.py')
    assert np.allclose(settings['sd_reference_m_s'], settings['sd_reference_m_s'][0])
    reference = settings['sd_reference_m_s'][0]
    source.update(mean_velocity_m_s=settings['mean_velocity_m_s'],
        sd_reference_m_s=settings['sd_reference_m_s'],
        motion_amplitude_factors=[sd/reference for sd in settings['component_sd_levels_m_s']],
        component_sd_levels_m_s=settings['component_sd_levels_m_s'],
        mean_source=dict(method=settings['selection'], observed_ok_moments='ok_moments_summary.json'),
        motion_target=settings['target'],
        motion_revision=dict(parent_inventory=str(args.parent.resolve()),
            parent_inventory_sha256=checksum(args.parent/'inventory.json'),
            moments_source=str(args.moments.resolve()),
            evidence_sha256={p.name: checksum(p) for p in args.output.iterdir() if p.is_file()},
            fields=moments['fields'], missing=moments['missing'], storms=moments['storms'],
            weighting=moments['weighting'], population_sd_ddof=0))
    atomic_json(args.output/'inventory.json', source)
    print(json.dumps(dict(output=str(args.output), means=source['mean_velocity_m_s'],
                         component_sd_levels_m_s=source['component_sd_levels_m_s']), indent=2))


if __name__ == '__main__':
    main()
