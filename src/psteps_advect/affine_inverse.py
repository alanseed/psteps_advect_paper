"""Local affine correction of the frozen transport inverse, with new validation.

The previous validation is now bias-calibration data, not independent evidence.
Boundary estimates are censored and excluded from the affine anchors.
"""
from .provenance import ensure_writable
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from pathlib import Path
import argparse
import fcntl
import json
import shutil
import warnings

import numpy as np
from .cases_io import atomic_json
from .lk_variograms import clean
from .lk_inverse import BINS, fit_curve
from .spatial_structure import EDGES
from .synthetic_lk import ROOT
from .transport_inverse import (
    checksum, execute_job, execution_identity, job_key,
    median_curve, seeds_for,
)

SOURCE = Path.home()/'data/alan/psteps_advect_data/runs/lk_inverse/transport_only_v1'
ARCHIVE = Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_inverse/transport_affine_v1'


def fit_affine(records):
    """OLS input beta = intercept + slope * recovered beta, interior only.

    With two usable anchors the line is determined exactly; its zero residual
    is not evidence of accuracy. Independent validation must supply that evidence.
    """
    usable = [r for r in records if not r['boundary']]
    x = np.array([r['recovered_beta'] for r in usable], float)
    y = np.array([r['input_beta'] for r in usable], float)
    if len(x) < 2 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.ptp(x) < 1e-8:
        raise ValueError('At least two distinct finite interior anchors required')
    slope = float(np.dot(x-x.mean(), y-y.mean()) / np.dot(x-x.mean(), x-x.mean()))
    if slope <= 0:
        raise ValueError('Nonpositive inverse response')
    intercept = float(y.mean() - slope*x.mean())
    return dict(intercept=intercept, slope=slope, raw_beta_range=[float(x.min()), float(x.max())],
                input_beta_range=[float(y.min()), float(y.max())], anchors=len(x),
                residual_degrees_of_freedom=len(x)-2,
                excluded_boundary_inputs=[r['input_beta'] for r in records if r['boundary']],
                status='provisional_local_correction')


def apply_affine(model, raw_beta, boundary=False):
    """Return a corrected estimate only within the uncensored calibration range."""
    lo, hi = model['raw_beta_range']
    if boundary or not np.isfinite(raw_beta) or not lo <= raw_beta <= hi:
        return None
    return float(model['intercept'] + model['slope']*raw_beta)


def inventory(c):
    return [dict(stage='validation', beta=float(b), member=m)
            for b in c['validation_betas'] for m in range(c['validation_members'])]


def configure(out, source=SOURCE):
    ensure_writable(out)
    if out.exists():
        raise ValueError('Use a new archive for configuration')
    c = deepcopy(json.loads((source/'experiment.json').read_text()))
    summary = json.loads((source/'summary.json').read_text())
    model = fit_affine(summary['recovery'])
    c.update(name='transport_affine_v1', master_seed=2026112305,
             parent_archive=str(source), parent_config_sha256=checksum(source/'experiment.json'),
             parent_summary_sha256=checksum(source/'summary.json'), affine=model,
             purpose='Previous validation becomes bias calibration. New master seed provides independent validation; classifier namespaces remain reserved.')
    old = json.loads((source/'experiment.json').read_text())
    previous = {tuple(seeds_for(old, dict(stage=s,beta=2.7,member=m)))
                for s in ['calibration','validation'] for m in range(32)}
    new = {tuple(seeds_for(c,j)) for j in inventory(c)}
    if not previous.isdisjoint(new):
        raise ValueError('Random streams overlap')
    out.mkdir(parents=True); (out/'trials').mkdir()
    shutil.copy2(source/'stochastic_event_frozen.py', out/'stochastic_event_frozen.py')
    # Snapshot the fitted forward curves: no refitting using the new validation.
    shutil.copy2(source/'forward_curves.npz', out/'parent_forward_curves.npz')
    c['forward_sha256'] = checksum(out/'parent_forward_curves.npz')
    atomic_json(out/'experiment.json', clean(c))
    atomic_json(ROOT/'configs/experiments/transport_affine_v1.json', clean(c))
    return c


def read_trials(out, c):
    groups = {}; hashes = {}
    for j in inventory(c):
        p = out/'trials'/f'{job_key(j)}.npz'
        record = json.loads(p.with_suffix('.json').read_text())
        if record['job'] != j or checksum(p) != record['sha256']:
            raise ValueError('Changed validation checkpoint')
        hashes[p.name] = record['sha256']
        with np.load(p, allow_pickle=False) as z:
            groups.setdefault(j['beta'], []).append(dict(
                lk=z['own_s2'][1].mean(0), sampled=z['own_s2'][0].mean(0),
                dense=z['dense_s2'].mean(0)))
    return groups, hashes


def recover_condition(beta, members, grid, forward, model, minimum_members):
    """Keep exploratory estimates distinct from support-qualified validation."""
    values = np.array([m['lk'] for m in members])
    count = np.isfinite(values).sum(0)
    supported = bool(np.all(count[BINS] >= minimum_members))
    # Retain an explicitly exploratory fit when the predeclared gate fails.
    # This does not lower the primary validation requirement.
    curve, _ = median_curve(values, 1)
    fit = fit_curve(grid, forward, curve)
    corrected = apply_affine(model, fit['beta'], fit['boundary'])
    return dict(input_beta=beta, raw_beta=fit['beta'], raw_error=fit['beta']-beta,
        boundary=fit['boundary'], corrected_beta=corrected,
        corrected_error=None if corrected is None else corrected-beta,
        availability='within_anchor_range' if corrected is not None else 'boundary_or_outside_anchor_range',
        log_rmse=fit['log_rmse'], eligible_members=count,
        validation_supported=supported,
        evidence_status='independent_validation' if supported else 'exploratory_insufficient_support')


def analyse(out):
    ensure_writable(out)
    c = json.loads((out/'experiment.json').read_text())
    if checksum(out/'parent_forward_curves.npz') != c['forward_sha256']:
        raise ValueError('Changed forward calibration')
    with np.load(out/'parent_forward_curves.npz') as z:
        grid, forward = z['grid'], z['curves']
    groups, hashes = read_trials(out,c); results = []
    for beta, members in groups.items():
        results.append(recover_condition(beta, members, grid, forward, c['affine'], c['minimum_members']))
    available = [r for r in results if r['corrected_beta'] is not None]
    paired_raw = np.mean([abs(r['raw_error']) for r in available]) if available else None
    corrected_mae = np.mean([abs(r['corrected_error']) for r in available]) if available else None
    summary = dict(affine=c['affine'], independent_recovery=results,
        corrected_conditions_available=len(available), total_conditions=len(results),
        paired_raw_mae=paired_raw, paired_corrected_mae=corrected_mae,
        all_condition_raw_mae=np.mean([abs(r['raw_error']) for r in results]),
        independent_member_blocks=c['validation_members'], image_pairs=len(inventory(c)),
        independent_validation_passed_support=all(r['validation_supported'] for r in results),
        metrics_status='independent_validation' if all(r['validation_supported'] for r in results) else 'exploratory_insufficient_support',
        adoption='diagnostic_only',
        interpretation='Affine beta estimator correction only. Frozen forward curves, observed S2 fit, physical amplitudes and generator adoption are unchanged.')
    atomic_json(out/'summary.json', clean(summary))
    atomic_json(out/'affine_calibration.json', dict(c['affine'],
        source_summary_sha256=c['parent_summary_sha256'], validation_summary_sha256=checksum(out/'summary.json')))
    analysis_dir=out/'analysis_source'; analysis_dir.mkdir(exist_ok=True)
    shutil.copy2(Path(__file__),analysis_dir/Path(__file__).name)
    atomic_json(out/'analysis_provenance.json', dict(source_sha256=checksum(Path(__file__)), members=hashes,
        forward_sha256=c['forward_sha256']))
    figures(out, c, groups, summary)
    atomic_json(out/'status.json', dict(status='complete', trials=len(inventory(c)), adoption='diagnostic_only'))
    print(json.dumps(clean(summary), indent=2), flush=True)


def quantiles(values):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanquantile(values, [.1,.5,.9], axis=0)


def figures(out, c, groups, summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':9, 'axes.spines.top':False,
                         'axes.spines.right':False, 'pdf.fonttype':42})
    h = (EDGES[:-1]+EDGES[1:])/2
    fig, axes = plt.subplots(1,3,figsize=(7.2,2.8),sharex=True,sharey=True,layout='constrained')
    for ax, (beta,members) in zip(axes, sorted(groups.items())):
        for key, color, style, label, alpha in [
            ('dense','.5','--','Full-grid transport truth',.10),
            ('lk','black','-','LK estimates',.18)]:
            low,mid,high = quantiles(np.array([m[key] for m in members])/2)
            ax.fill_between(h[BINS],low[BINS],high[BINS],color=color,alpha=alpha,lw=0)
            ax.loglog(h[BINS],mid[BINS],color=color,ls=style,lw=1.2,label=label)
        ax.set_title(rf'$\beta={beta:.1f}$'); ax.set_xlabel('Separation (km)')
        ax.grid(alpha=.12)
    axes[0].set_ylabel(r'Standardised semivariance $\gamma(h)$')
    axes[0].legend(frameon=False,fontsize=6,loc='lower right')
    save_figure(fig, 'transport_affine_variograms', out)
    fig, ax = plt.subplots(figsize=(3.6,3.3),layout='constrained')
    r = summary['independent_recovery']; x = [v['input_beta'] for v in r]
    ax.plot([2.2,3.4],[2.2,3.4],':',color='.6')
    ax.plot(x,[v['raw_beta'] for v in r],'o--',color='.5',label='Uncorrected')
    usable = [v for v in r if v['corrected_beta'] is not None]
    ax.plot([v['input_beta'] for v in usable],[v['corrected_beta'] for v in usable],
            's-',color='black',label='Affine (supported range)')
    ax.set_xlabel(r'Prescribed $\beta$'); ax.set_ylabel(r'Recovered $\beta$')
    ax.legend(frameon=False,fontsize=7); ax.grid(alpha=.12)
    save_figure(fig, 'transport_affine_recovery', out)


def save_figure(fig, name, out):
    import matplotlib.pyplot as plt
    for ext in ['pdf','png']:
        fig.savefig(ROOT/'figs'/f'{name}.{ext}', dpi=400)
    plt.close(fig)
    atomic_json(ROOT/'figs'/f'{name}_provenance.json', dict(archive=str(out),
        config_sha256=checksum(out/'experiment.json'), summary_sha256=checksum(out/'summary.json'),
        analysis_sha256=checksum(Path(__file__)),
        payload_inventory_sha256=checksum(out/'analysis_provenance.json')))


def run(out, workers):
    ensure_writable(out)
    with (out/'.coordinator.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError('Another coordinator owns this archive') from error
        c = json.loads((out/'experiment.json').read_text()); execution_identity(out,c)
        source_hash = checksum(Path(__file__)); identity = out/'affine_execution.json'
        if identity.exists() and json.loads(identity.read_text())['source_sha256'] != source_hash:
            raise ValueError('Affine runner changed; use a new archive')
        atomic_json(identity, dict(source_sha256=source_hash))
        shutil.copy2(Path(__file__),out/'source'/Path(__file__).name)
        failures=[]; todo=inventory(c)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures={pool.submit(execute_job,(str(out),c,j)):j for j in todo}
            for n,future in enumerate(as_completed(futures),1):
                try:
                    print(f'{future.result()} complete ({n}/{len(todo)})', flush=True)
                except Exception as error:
                    failures.append(dict(job=futures[future],error=repr(error)))
                atomic_json(out/'status.json',dict(status='running',processed=n,expected=len(todo),failures=failures))
        if failures:
            atomic_json(out/'status.json',dict(status='failed',failures=failures))
            raise ValueError('Trial failures; see status.json')
        analyse(out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--configure',action='store_true')
    p.add_argument('--analyse-only',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    if a.workers<1: p.error('Positive worker count required')
    if a.configure: configure(a.archive)
    if a.analyse_only: analyse(a.archive)
    else: run(a.archive,a.workers)

if __name__=='__main__': main()
