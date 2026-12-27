"""Export E2-normalized E5 budgets, independently checking saved censor masks."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

import numpy as np
from .cases_io import atomic_json
from .e2_sources import checksum, serial
from .e5_evolution import validate

TERMS = ('mse_e', 'mse_d', 'mse_r', 'cross_dr')


def normalized_budget(truth, prediction, observed, variance):
    """Component budgets use the same full-grid variance on every support."""
    variance = np.asarray(variance, float)
    if variance.shape != (2,) or not np.all(np.isfinite(variance) & (variance > 0)):
        raise ValueError('Two positive full-grid truth component variances required')
    d = prediction - truth
    r = observed - prediction
    e = observed - truth
    physical = np.array([np.mean(e*e, axis=0), np.mean(d*d, axis=0),
                         np.mean(r*r, axis=0), 2*np.mean(d*r, axis=0)])
    normalized = physical / variance
    np.testing.assert_allclose(normalized[0], normalized[1:].sum(axis=0),
                               rtol=1e-12, atol=1e-12)
    return physical, normalized


def export(output, analysis_name='analysis_censored95_v1', name='normalized_second_moments_v1'):
    output = Path(output)
    config = validate(output)
    analysis = output / analysis_name
    folder = analysis / name
    if Path(name).name != name or folder.exists():
        raise ValueError('Use a new single-directory export name')
    assert json.loads((analysis/'verification.json').read_text())['passed']
    fields = json.loads((analysis/'per_field_scores.json').read_text())
    manifest = json.loads((analysis/'analysis_manifest.json').read_text())
    assert checksum(output/'summary.json') == manifest['ordinary_summary_sha256']
    groups = defaultdict(list)
    exports = []
    maximum_error = maximum_closure = 0.
    expected = len(config['inputs']) * len(config['rates']) * 2
    assert len(fields) == expected
    with np.load(analysis/'retained_track_masks.npz') as masks:
        assert set(masks.files) == {field['key'] for field in fields}
        for index, field in enumerate(fields, 1):
            key = field['key']
            path = output/'pairs'/f'{key}.npz'
            assert checksum(path) == manifest['inputs'][key]['payload_sha256']
            assert checksum(path.with_suffix('.json')) == manifest['inputs'][key]['record_sha256']
            record = json.loads(path.with_suffix('.json').read_text())
            with np.load(path) as z:
                variance = np.var(z['interval_velocity'][:, z['truth_valid']], axis=1)
                np.testing.assert_allclose(variance, record['variance_truth_m2_s2'], atol=1e-12)
                eligible = z['gaussian8_eligible']
                mask = masks[key]
                norms = np.linalg.norm(z['velocity_m_s'][eligible]-z['predictions'][3, eligible], axis=1)
                ix = np.flatnonzero(eligible)
                drop = (len(ix)+19)//20
                independent_mask = np.zeros(len(eligible), bool)
                independent_mask[ix[np.argsort(norms, kind='stable')[:len(ix)-drop]]] = True
                np.testing.assert_array_equal(mask, independent_mask)
                assert field['n_retained'] == int(mask.sum())
                if len(ix):
                    np.testing.assert_allclose(np.quantile(norms, [.5, .9, .95, .99, 1.]),
                                               field['raw_vector_residual_quantiles'], atol=1e-12)
                    energy = norms**2
                    if energy.sum() > 0:
                        removed = float(np.sum(energy[~mask[ix]])/energy.sum())
                        np.testing.assert_allclose(removed, field['removed_residual_energy_fraction'], atol=1e-12)
                for mode, use in [('ordinary', eligible), ('censored95', mask)]:
                    score = field[mode]
                    assert int(use.sum()) == score['n']
                    if score['status'] != 'scorable':
                        continue
                    physical, normalized = normalized_budget(z['predictions'][0, use],
                        z['predictions'][3, use], z['velocity_m_s'][use], variance)
                    stored = np.array([score['budget'][term] for term in TERMS])
                    maximum_error = max(maximum_error, float(np.max(abs(physical-stored))))
                    np.testing.assert_allclose(physical, stored, rtol=1e-12, atol=1e-12)
                    np.testing.assert_allclose(np.sqrt(physical[2].mean()), score['rmse'], atol=1e-12)
                    maximum_closure = max(maximum_closure,
                        float(np.max(abs(normalized[0]-normalized[1:].sum(axis=0)))))
                    group = (mode, field['rate'], field['condition'], field['environment'],
                             field['beta'], field['amplitude'])
                    groups[group].append(normalized.mean(axis=1))
                    exports.append(dict(key=key, population=mode, variance_truth_m2_s2=variance,
                        normalized_component_terms={term: normalized[i] for i, term in enumerate(TERMS)}))
            if index % 576 == 0:
                print(f'Normalized budgets: {index}/{expected} saved pairs verified', flush=True)
    conditions = [dict(population=k[0], rate=k[1], condition=k[2], environment=k[3],
                       beta=k[4], amplitude=k[5], fields=len(v),
                       **dict(zip(TERMS, np.mean(v, axis=0)))) for k, v in sorted(groups.items())]
    rows = []
    for mode in ['ordinary', 'censored95']:
        for rate in ['slow', 'median', 'fast']:
            for condition in ['transport', 'evolving']:
                cells = [r for r in conditions if (r['population'], r['rate'], r['condition']) == (mode, rate, condition)]
                values = np.mean([[r[t] for t in TERMS] for r in cells], axis=0)
                np.testing.assert_allclose(values[0], values[1:].sum(), atol=1e-12)
                rows.append(dict(population=mode, rate=rate, condition=condition,
                    fields=sum(r['fields'] for r in cells), conditions=len(cells), **dict(zip(TERMS, values))))
    folder.mkdir()
    result = dict(created_utc=datetime.now(timezone.utc).isoformat(), time_zone='UTC', rows=rows,
        conditions=conditions, per_field_component_terms=exports,
        definition='Each component term / same full-grid interval-truth component variance; U/V equally within field, blocks within environment/beta/amplitude condition, conditions equally. Supports labelled separately.',
        source_hashes={str(p.relative_to(output)): checksum(p) for p in [output/'experiment.json',
            analysis/'analysis_manifest.json', analysis/'per_field_scores.json', analysis/'retained_track_masks.npz',
            analysis/'summary.json']}, calculation_source_sha256=checksum(__file__),
        verification=dict(passed=True, pairs=expected, independent_saved_mask_ranking=True,
            raw_tail_quantiles_and_removed_energy=True, independent_raw_budget_max_difference=maximum_error,
            maximum_normalized_identity_closure=maximum_closure, original_data_and_scores_unchanged=True))
    atomic_json(folder/'normalized_second_moments.json', serial(result))
    shutil.copyfile(__file__, folder/'calculation_source.py')
    text = '## Normalized second-moment budgets\n\n'
    for mode, title in [('ordinary', 'Ordinary'), ('censored95', '95% retained')]:
        text += f'### {title}\n\n| Rate | Pair | Total error | Smoothing | Residual | Signed cross | Fields |\n'
        text += '|---|---|---:|---:|---:|---:|---:|\n'
        for row in rows:
            if row['population'] == mode:
                text += f'| {row["rate"].capitalize()} | {row["condition"].capitalize()} | '
                text += ' | '.join(f'{row[t]:.6f}' for t in TERMS) + f' | {row["fields"]} |\n'
        text += '\n'
    (folder/'tables.md').write_text(text)
    figures(folder, rows, config['stage'])
    return serial(dict(rows=rows, verification=result['verification']))


def figures(folder, rows, stage):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), layout='constrained', sharex=True)
    for i, mode in enumerate(['ordinary', 'censored95']):
        for j, condition in enumerate(['transport', 'evolving']):
            ax = axes[i, j]
            selected = [r for r in rows if r['population'] == mode and r['condition'] == condition]
            for term, label, style in [('mse_e', 'Total error', 'k-'), ('mse_d', 'Smoothing', 'C0-'),
                    ('mse_r', 'Residual', 'C1-'), ('cross_dr', 'Signed cross', 'C2--')]:
                ax.plot(range(3), [r[term] for r in selected], style, marker='o', ms=4, label=label)
            ax.set(title=f'{"Ordinary" if i == 0 else "95% retained"}: {condition}',
                   xticks=range(3), xticklabels=['Slow', 'Median', 'Fast'])
            ax.axhline(0, color='.7', lw=.5)
            if j == 0:
                ax.set_ylabel('Normalized second moment')
            if i == 1:
                ax.set_xlabel('Prescribed evolution rate')
    axes[0, 0].legend(fontsize=7)
    fig.suptitle(f'E5 {stage}: Gaussian8 second-moment budgets')
    fig.savefig(folder/'normalized_second_moments.pdf')
    fig.savefig(folder/'normalized_second_moments.png', dpi=400)
    plt.close(fig)
    (folder/'figure_caption.txt').write_text(
        'Each component budget is normalized by the same full-grid interval-truth component variance, '
        'then averaged equally over U/V, blocks within conditions, and environment/beta/amplitude conditions. '
        'Different panels have independent vertical scales. Cross terms remain signed; the total equals '
        'smoothing plus residual plus cross. Censoring changes support, not truth normalization or LK acceptance.\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--analysis-name', default='analysis_censored95_v1')
    parser.add_argument('--name', default='normalized_second_moments_v1')
    args = parser.parse_args()
    print(json.dumps(export(args.output, args.analysis_name, args.name), indent=2))
