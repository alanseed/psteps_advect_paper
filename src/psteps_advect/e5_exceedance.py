"""Block-weighted uncensored E5 residual exceedance plots and support checks."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

import numpy as np
from .cases_io import atomic_json
from .e2_sources import checksum, serial

RATES = ('slow', 'median', 'fast')


def exceedance(values, thresholds):
    """Strict empirical P(X > x), with equal weights for vectors within field."""
    values = np.sort(np.asarray(values, float))
    if not len(values) or not np.isfinite(values).all():
        raise ValueError('Finite nonempty field residuals required')
    return (len(values)-np.searchsorted(values, thresholds, side='right'))/len(values)


def analyse(output, name='analysis_exceedance_v1'):
    root = Path(output)
    folder = root/name
    if folder.exists() or Path(name).name != name:
        raise ValueError('Choose a new single-directory analysis name')
    acceptance = json.loads((root/'final_acceptance.json').read_text())
    assert acceptance['numerical_audit_passed'] and acceptance['pairs'] == 6912
    scores_path = root/'analysis_censored95_v1/per_field_scores.json'
    assert checksum(scores_path) == acceptance['output_sha256'][str(scores_path.relative_to(root))]
    fields = [f for f in json.loads(scores_path.read_text()) if f['condition'] == 'evolving']
    environments = sorted({f['environment'] for f in fields})
    blocks = sorted({(f['environment'], f['block']) for f in fields})
    assert len(blocks) == 192 and len(environments) == 6
    block_index = {block: i for i, block in enumerate(blocks)}
    raw_grid = np.geomspace(.1, 1000., 321)
    scaled_grid = np.geomspace(.1, 2000., 321)
    grids = {'absolute': raw_grid, 'median_scaled': scaled_grid}
    curves = {mode: np.zeros((3, 192, len(grid))) for mode, grid in grids.items()}
    vector_counts = np.zeros((3, 192), int)
    field_counts = np.zeros((3, 192), int)
    residuals = {}
    for i, field in enumerate(fields, 1):
        key = field['key']
        with np.load(root/'pairs'/f'{key}.npz') as z:
            use = z['gaussian8_eligible']
            residual = z['velocity_m_s'][use]-z['predictions'][3, use]
        magnitude = np.linalg.norm(residual, axis=1)
        assert len(magnitude) == field['n_eligible']
        np.testing.assert_allclose(np.quantile(magnitude, [.5, .9, .95, .99, 1.]),
            field['raw_vector_residual_quantiles'], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(np.mean(residual**2, axis=0),
            field['ordinary']['component_mse'], rtol=1e-12, atol=1e-12)
        median = float(np.median(magnitude))
        if median <= 0:
            raise ValueError('Median scaling requires positive within-field median')
        ri = RATES.index(field['rate'])
        bi = block_index[(field['environment'], field['block'])]
        for mode, values in [('absolute', magnitude), ('median_scaled', magnitude/median)]:
            curves[mode][ri, bi] += exceedance(values, grids[mode])/6
        vector_counts[ri, bi] += len(magnitude)
        field_counts[ri, bi] += 1
        residuals[key] = magnitude
        if i % 576 == 0:
            print(f'Exceedance extraction: {i}/{len(fields)} evolving fields', flush=True)
    assert (field_counts == 6).all()
    # Stratified block bootstrap: same draws across rates and all six motion cases.
    rng = np.random.default_rng(2026112701)
    weights = np.zeros((1000, 192))
    for e in environments:
        indices = np.array([i for i, b in enumerate(blocks) if b[0] == e])
        assert len(indices) == 32
        draws = rng.integers(0, 32, (1000, 32))
        for j, draw in enumerate(draws):
            weights[j, indices] = np.bincount(draw, minlength=32)/192
    reports = {}
    for mode, values in curves.items():
        rows = []
        for ri, rate in enumerate(RATES):
            samples = weights@values[ri]
            mean = values[ri].mean(axis=0)
            lower, upper = np.quantile(samples, [.025, .975], axis=0)
            contributing = np.sum(values[ri] > 0, axis=0)
            rows.append(dict(rate=rate, vectors=int(vector_counts[ri].sum()), fields=1152,
                independent_blocks=192, exceedance=mean, lower=lower, upper=upper,
                contributing_blocks=contributing,
                supported_thresholds=grids[mode][contributing >= 20]))
        reports[mode] = dict(thresholds=grids[mode], rates=rows)
    folder.mkdir()
    np.savez_compressed(folder/'field_residual_norms.npz', **residuals)
    np.savez_compressed(folder/'block_curves_and_bootstrap_weights.npz', weights=weights,
        absolute=curves['absolute'], median_scaled=curves['median_scaled'], blocks=blocks)
    result = dict(created_utc=datetime.now(timezone.utc).isoformat(), time_zone='UTC', reports=reports,
        quantity='Uncensored Gaussian8 vector residual norm |y-p| for actual accepted eligible LK features; not raw LK speed.',
        weighting='Vectors equally within field; six motion conditions equally within block; 32 blocks within environment; six environments equally.',
        uncertainty='1000 paired block bootstrap draws, stratified by environment; pointwise 95% intervals conditional on these fixed environments. Not vector-independent or simultaneous bands.',
        support_rule='Solid line and ribbon where at least 20 independent blocks have an exceedance; dashed beyond. Descriptive display rule, not censoring or a proof of tail reliability.',
        scaling='Companion uses each field residual norm divided by its own uncensored median, then the same weighting and bootstrap.',
        source_acceptance_sha256=checksum(root/'final_acceptance.json'),
        source_per_field_scores_sha256=checksum(scores_path), source_sha256=checksum(__file__),
        verification=dict(eligible_counts=True, all_uncensored_quantiles_and_component_mse_match_accepted_archive=True,
            six_motion_fields_per_block=True, extracted_norms_sha256=checksum(folder/'field_residual_norms.npz')))
    atomic_json(folder/'summary.json', serial(result))
    shutil.copyfile(__file__, folder/'analysis_source.py')
    render(folder, result)
    return serial({mode: [{k: r[k] for k in ['rate', 'vectors', 'fields', 'independent_blocks']}
                           for r in report['rates']] for mode, report in reports.items()})


def render(folder, result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for mode, report in result['reports'].items():
        fig, ax = plt.subplots(figsize=(7.2, 4.8), layout='constrained')
        x = np.asarray(report['thresholds'])
        for row, color in zip(report['rates'], ['#2166ac', '#666666', '#b2182b']):
            mean, lower, upper = [np.asarray(row[k]) for k in ['exceedance', 'lower', 'upper']]
            supported = np.asarray(row['contributing_blocks']) >= 20
            good = mean > 0
            ax.plot(x[good], mean[good], '--', color=color, lw=1., alpha=.6)
            ax.plot(x[supported & good], mean[supported & good], color=color, lw=1.8,
                    label=row['rate'].capitalize())
            ribbon = supported & (lower > 0)
            ax.fill_between(x, lower, upper, where=ribbon, color=color, alpha=.13, lw=0)
        ax.set(xscale='log', yscale='log', ylim=(1e-5, 1),
            xlabel='Vector residual threshold (m/s)' if mode == 'absolute' else 'Vector residual / within-field median',
            ylabel='Exceedance probability', title='Lucas–Kanade residuals under rainfall evolution' if mode == 'absolute' else 'E5 relative residual tails: median-scaled fields')
        ax.grid(True, which='major', color='.88', lw=.5)
        ax.legend(title='Evolution rate', frameon=False)
        fig.savefig(folder/f'{mode}_exceedance.pdf')
        fig.savefig(folder/f'{mode}_exceedance.png', dpi=400)
        plt.close(fig)
    (folder/'caption.md').write_text('''Uncensored Gaussian8 vector-residual exceedance for slow, median and fast evolving pairs.
Each field contributes an empirical exceedance probability; average fields with equal
motion-condition/block/environment weights. These are mixtures across six fixed rainfall
environments, three motion beta values and two amplitudes. Shading is a pointwise 95%
stratified block-bootstrap interval from 1,000 paired draws. Solid lines have exceedances
in at least 20 independent blocks; dashed continuations have weaker block support and
are descriptive only. Dashed segments are not additional accepted scientific range.
The companion figure divides residual norm by its within-field uncensored median to
separate relative tail shape from error scale. Neither plot estimates a tail index,
proves a power law, nor treats correlated vectors as independent observations.
Source norms were checked against every field's accepted quantiles and component MSE;
the previously audited 32-GB image payloads were not rehashed for this reporting step.
All timestamps are UTC.
''')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--name', default='analysis_exceedance_v1')
    args = parser.parse_args()
    print(json.dumps(analyse(args.output, args.name), indent=2))
