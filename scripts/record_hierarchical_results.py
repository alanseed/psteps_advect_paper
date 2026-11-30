"""Append verified Experiment 1 results and freeze review artifacts; no source DB writes."""
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil
import numpy as np
from bson import json_util
from pysteps_param import get_db
from run_hierarchical_tracking import ARCHIVE,RUN

ROOT=Path(__file__).resolve().parents[1]


def main():
    figures=ROOT/'figs/experiment1_hierarchical'
    s=json.loads((figures/'summary.json').read_text());v=json.loads((ARCHIVE/'verification.json').read_text())
    assert s['slots']==810 and s['data_pairs']==809 and v['status']=='passed'
    for name,digest in s['outputs'].items():assert sha256((figures/name).read_bytes()).hexdigest()==digest
    now=datetime.now(timezone.utc);stamp=now.strftime('%Y%m%dT%H%M%SZ')
    archived=ARCHIVE/('analysis_'+stamp);archived.mkdir(exist_ok=False)
    shutil.copytree(figures,archived/'figures')
    for name in ['plot_hierarchical_tracking.py','verify_hierarchical_tracking.py','record_hierarchical_results.py']:
        shutil.copy2(ROOT/'scripts'/name,archived/name)
    for name in ['e1_hierarchical_pilot.log','e1_hierarchical_full.log','e1_hierarchical_verify.log','e1_hierarchical_figures.log']:
        p=Path('/tmp')/name
        if p.exists():shutil.copy2(p,archived/name)
    rows=[json_util.loads(p.read_text()) for p in sorted((ARCHIVE/'pairs').glob('*.json'))]
    comparison={}
    for name in ['A','B']:
        delta=np.array([[r['points'][name]['hier_total_'+c]-r['points'][name]['raw_total_'+c]
            for c in ['u','v']] for r in rows if r['points'][name]['hier_total_u'] is not None])
        comparison[name]=dict(total_vector_difference_rms_m_s=float(np.sqrt(np.mean(np.sum(delta**2,axis=1)))),
            total_vector_difference_p95_m_s=float(np.quantile(np.linalg.norm(delta,axis=1),.95)))
    comparison['hier_better_common_alignment_pairs']=sum(r['metrics']['hier_alignment_mse_dbr']<r['metrics']['raw_alignment_mse_dbr']
        for r in rows if r['metrics'].get('common_pixels',0)>0)
    comparison['alignment_pairs']=s['alignment']['common_pair_count']
    (archived/'comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    maximum=max(z['independent_kriging_point_max_error_m_s'] for z in v['independent_sample_checks'])
    record=[f'\n\n## Experiment 1 results — {now.strftime("%Y-%m-%d %H:%M:%S UTC")}\n',
        f'Run `{RUN}` completed and verified. This is the July development-event evaluation, not independent motion truth or forecast validation. The implementation uses a single global translation per pair; residual-field forecasting remains unimplemented.\n',
        f'Archive: `{ARCHIVE}`. Frozen analysis/figure snapshot: `{archived}`. Configuration SHA-256: `{s["configuration_sha256"]}`.\n',
        '### Availability, publication and numerical verification\n',
        '810 planned pairs: 809 have both dense backward-LK reconstructions; the initial pair remains unavailable because its predecessor is missing. All planned timestamps are retained. Point A has 468 wet samples (39 h), and B has 462 (38.5 h). Sources were read without modification.\n',
        f'All sparse/dense GridFS payload hashes, corresponding local files, source-code/input hashes, pair identities, point samples and nearest-vector distances passed verification. No orphan GridFS files were found. Fresh LK extraction after independently aligning the images matched saved tracks exactly at indices 1, 385 and 809 for both arms. Independent direct-Bessel augmented-system OK predictions at A/B differed from stored fields by at most {maximum:.3g} m/s. Float32 recomposition and departure identities passed their stated tolerances. The six synthetic controls passed; the exact constant-residual case produced an outlier-covariance singularity warning, without a recovery failure.\n',
        '### Point variability\n',
        'Sample SDs over all available event times. Components are forward-equivalent m/s at current-image origins. Residual means are neither removed nor constrained.\n',
        '| Point/component | Total SD (m/s) | Residual SD (m/s) | Residual mean (m/s) | 4-hour increment SD: total / residual (m/s) |\n',
        '| --- | ---: | ---: | ---: | ---: |\n']
    for name in ['A','B']:
        p=s['points'][name]
        for c in ['u','v']:
            total=p['components']['hier_total_'+c];res=p['components']['hier_residual_'+c]
            lt=p['lag_increments']['hier_total_'+c]['240']['sd'];lr=p['lag_increments']['hier_residual_'+c]['240']['sd']
            record.append(f'| {name} / {c.upper()} | {total["sd"]:.3f} | {res["sd"]:.3f} | {res["mean"]:.3f} | {lt:.3f} / {lr:.3f} |\n')
    record += ['\nThe event-scale component SD and lagged-increment curves describe how much variation remains after removing the global estimate. They do not by themselves establish a scaling exponent, a stationary residual process or physical transport accuracy.\n',
        '### Effect of compensating before tracking\n',
        '| Point | RMS vector difference: hierarchical minus uncompensated total (m/s) | P95 vector difference (m/s) |\n',
        '| --- | ---: | ---: |\n']
    for name in ['A','B']:
        r=comparison[name];record.append(f'| {name} | {r["total_vector_difference_rms_m_s"]:.3f} | {r["total_vector_difference_p95_m_s"]:.3f} |\n')
    matched=s['matched_current_origins']
    record.append(f'\nAt exact current-image feature origins accepted by both arms, the pooled RMS vector difference is {matched["pooled_vector_difference_rms_m_s"]:.3f} m/s across {matched["pooled_vector_count"]} matched observations. This is agreement between estimators, not a truth-based error estimate.\n')
    record += ['\nBoth fresh arms share current-image origins and supported-patch acceptance. The original forward-origin archive is retained as historical context and is not used as a direction-matched control.\n',
        '### Common-support rainfall alignment\n',
        'Equal-time means of transformed-rain alignment MSE, in squared dBR units, over the same finite pixels for global-only and both reconstructed maps. Dry pixels are included. These are descriptive development scores; rainfall evolution can be absorbed into displacement.\n',
        '| Method | Mean per-pair alignment MSE |\n','| --- | ---: |\n']
    for arm,label in [('global','Global only'),('raw','Uncompensated backward LK + OK'),('hier','Hierarchical backward LK + OK')]:
        record.append(f'| {label} | {s["alignment"][arm]["mean"]:.4f} |\n')
    record.append(f'\nHierarchical alignment has lower MSE than the uncompensated control in {comparison["hier_better_common_alignment_pairs"]}/{comparison["alignment_pairs"]} pairs. No statistical independence or general superiority is inferred from this count.\n')
    a=s['points']['A'];b=s['points']['B']
    mse_relative=100*(s['alignment']['hier']['mean']/s['alignment']['raw']['mean']-1)
    record += ['### Initial scientific interpretation\n',
        'At A, global removal reduces both event-wide component SDs and the 4-hour increment SDs. At B, event-wide SDs are also lower, but the residual U 4-hour increment SD is larger than that of total U, while V is similar. Background removal therefore does not uniformly suppress long-lag variation; substantial evolving spatial departures remain at B. This is compatible with a background that does not capture all differential motion, but does not identify rotation or a particular physical mechanism.\n',
        'The residual increment SD is larger than total-motion increment SD at the 5-minute lag for both components at both points. Estimated background fluctuations can move into the residual through subtraction; these curves alone cannot separate real differential motion from global-estimation error and tracking/reconstruction effects. No stationary residual process or scaling exponent is inferred.\n',
        f'Hierarchical mean common-support alignment MSE is {mse_relative:.2f}% higher than the fresh uncompensated backward control. This development diagnostic provides no alignment advantage for compensation in this event/configuration. The hierarchical decomposition is implemented, but its superiority or optimality is not established.\n']
    record += ['### Review artifacts and limits\n',
        'Figures are under `figs/experiment1_hierarchical/`: `point_A_timeseries`, `point_B_timeseries`, `temporal_increments`, and seven preselected `map_NNNN` views, each as PNG/PDF. CSVs preserve point samples and increment statistics; `summary.json` and `caption.txt` document provenance and interpretation. Map arrows show supported sparse observations, with matching velocity scales across panels.\n',
        'The residual retains broad spatial structure and a nonzero mean by construction of the unconstrained estimator. Point B is near the lower boundary, so the 31-pixel patch-support rule excludes origins within 15 pixels of that edge; its nearest supported tracks cannot be interpreted like the earlier unfiltered archive. Base-patch validity does not certify the full LK pyramid. Image alignment adds a bilinear resampling step, and the single-vector background may leave rotation/shear or multiple motion regimes. No residual mean removal, temporal smoothing, high-pass filtering or covariance retuning was applied.\n',
        '### Next decision\n',
        'Review the July maps and point series before extending to a spatially varying background, tuning residual covariance, or testing transport/evolution of the residual pattern. This entry completes the first bounded algorithm-development/event-diagnostic stage; it does not settle the optimal field for forecasting.\n']
    document=ROOT/'docs/motion_evolution_experiment.md'
    with document.open('a') as f:f.write('\n'.join(record))
    shutil.copy2(document,archived/'experiment_record.md')
    inventory={str(p.relative_to(archived)):sha256(p.read_bytes()).hexdigest() for p in archived.rglob('*') if p.is_file()}
    (archived/'artifacts.json').write_text(json.dumps(inventory,indent=2)+'\n')
    db=get_db(target_db='BOM_motion_evolution')
    db.runs.update_one({'_id':RUN},{'$set':dict(status='complete',completed_utc=now,
        analysis_archive=str(archived),artifact_manifest_sha256=sha256((archived/'artifacts.json').read_bytes()).hexdigest(),
        results_scope='July development-event diagnostic; no forecast validation')})
    print(json.dumps(dict(analysis_archive=str(archived),comparison=comparison),indent=2))


if __name__=='__main__':main()
