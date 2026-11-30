"""Append the verified oracle-background benchmark and preserve its review outputs."""
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil
from pysteps_param import get_db
from run_oracle_background import ARCHIVE,ROOT,RUN,CONFIG
from analyse_oracle_background import OUTPUT


def main():
    s=json.loads((OUTPUT/'summary.json').read_text());v=json.loads((ARCHIVE/'verification.json').read_text())
    assert v['status']=='passed' and s['scored_issues']==v['scored_issues']
    for name,h in s['outputs'].items():assert sha256((OUTPUT/name).read_bytes()).hexdigest()==h
    now=datetime.now(timezone.utc);dest=ARCHIVE/('analysis_'+now.strftime('%Y%m%dT%H%M%SZ'));dest.mkdir()
    shutil.copytree(OUTPUT,dest/'figures')
    for name in ['analyse_oracle_background.py','verify_oracle_background.py','record_oracle_background_results.py']:
        shutil.copy2(ROOT/'scripts'/name,dest/name)
    for name in ['e3_oracle_background_pilot.log','e3_oracle_background_full.log','e3_oracle_background_verify.log','e3_oracle_background_analysis.log']:
        p=Path('/tmp')/name
        if p.exists():shutil.copy2(p,dest/name)
    manifest=json.loads((ARCHIVE/'manifest.json').read_text());delta=s['paired_delta'];area=s['common_fraction']
    lines=[f'\n\n## Experiment 3 results — {now.strftime("%Y-%m-%d %H:%M:%S UTC")}\n',
        '### Retrospective oracle-background benchmark\n',
        f'Run `{RUN}` complete. Archive `{ARCHIVE}`; review snapshot `{dest}`; configuration SHA-256 `{manifest["configuration_sha256"]}`.\n',
        f'{s["planned_issues"]} planned issues and {s["scored_issues"]} scored paired cases. Excluded issue indices: {s["unavailable_issues"]}. The initial motion is unavailable at issue 0. The oracle arms intentionally use future analysed motion and are not operational forecasts.\n',
        'The residual w0(x) is fixed in Eulerian coordinates. For each future five-minute interval, the oracle uses the stored translation analysed from the full original domain, timestamped at the end of that interval. The same vector applies everywhere; no background is re-estimated from surviving rain, trajectories, common masks or forecast footprints. Twelve future vectors, through t0+60 min, are applied in reverse chronological order when tracing backward. Sixty one-minute midpoint steps and one final rain-rate interpolation are used. No extra rainfall or residual evolution.\n',
        '### Verification\n',
        f'Six synthetic controls and seven 60 s versus 30 s convergence cases passed. All published/local payload hashes, source/configuration identities and interval assignments passed. All {v["frozen_control_forecasts_exactly_match_experiment2"]} available frozen-control forecast grids, validity masks and departure grids exactly match Experiment 2. Full-domain analysed background values, source pair IDs and interval times match the original E1 records. Native pySTEPS piecewise-background departure checks passed at issue indices 1, 385 and 797 within float32 map precision. Independently recomputed correlations differ by at most {v["score_recomputation_max_absolute_error"]:.3g}; no orphan new-run payloads were found.\n',
        '### Primary +60 minute rain-rate correlations\n',
        'Scores include dry pixels on the identical common valid observed/forecast intersection across all four models per issue. These are new paired-mask scores; the frozen means may differ from Experiment 2 even though their forecast grids are identical.\n',
        '| Model | Mean correlation | Median | Mean model-specific valid area |\n',
        '| --- | ---: | ---: | ---: |\n']
    for name,label in [('frozen_background','Issue-time background only'),('frozen_total','Issue-time background + fixed residual'),
                       ('oracle_background','Analysed future background only'),('oracle_total','Analysed future background + fixed residual')]:
        x=s['models'][name];coverage=s['valid_fraction_per_model'][name]
        lines.append(f'| {label} | {x["mean"]:.6f} | {x["median"]:.6f} | {coverage["mean"]*100:.2f}% |\n')
    lines += [f'\nPrimary paired oracle-total minus frozen-total correlation difference: mean {delta["mean"]:+.6f}, median {delta["median"]:+.6f}, range {delta["min"]:+.6f} to {delta["max"]:+.6f}. Oracle-total is higher at {s["positive_delta_fraction"]*100:.2f}% of paired valid times.\n',
        f'Background-only oracle minus frozen-background-only mean correlation difference: {s["oracle_background_only_minus_frozen_background_only"]["mean"]:+.6f}. Common scoring area averages {area["mean"]*100:.2f}% (range {area["min"]*100:.2f}–{area["max"]*100:.2f}%). Model-specific losses outside that intersection are reported separately and are not scored as dry.\n',
        '### Temporal consistency\n','| Six-hour issue-time block start (UTC) | Cases | Mean oracle-total minus frozen-total correlation | Fraction positive |\n',
        '| --- | ---: | ---: | ---: |\n']
    for b in s['six_hour_blocks']:
        lines.append(f'| {b["block_start_utc"]} | {b["n"]} | {b["mean_delta"]:+.6f} | {b["positive_fraction"]*100:.1f}% |\n')
    word='increases' if delta['mean']>0 else 'decreases'
    lines += ['\n### Interpretation and limits\n',
        f'Within this July event and fixed-residual model, replacing the persisted issue-time background with its future analysed sequence {word} mean +60 minute rain-rate correlation. Temporal differences are shown without smoothing at every five-minute verifying valid time and in descriptive block summaries.\n',
        'This estimates the conditional benefit of knowing future analysed whole-domain background vectors; it is not a strict physical or mathematical upper bound. The analysed background is imperfect apparent rainfall motion, is influenced by changing rain coverage in the original full-domain analyses, and may interact with errors or offsets in the frozen initial residual. It is never refitted using a shrinking forecast footprint. The oracle deliberately uses future image pairs, including the final verifying image, so the result is not achievable forecast skill unless that background evolution can itself be predicted.\n',
        'The issue times overlap and belong to one development event; no independent-storm inference or significance test treating them as independent was made. Correlation measures pattern association and does not establish unbiased rain intensity. A different verification mask from Experiment 2 prevents direct comparison of its table means without rescoring.\n',
        '### Review artifacts and next decision\n',
        'See `figs/experiment3_oracle_background/correlation_timeseries.png`, `paired_comparison.png`, the three prespecified `nowcast_case_NNNN.png` examples and their PDFs. `per_issue_scores.csv` retains both issue and verifying valid UTC times, scores and coverage; `six_hour_blocks.csv`, `summary.json` and `caption.txt` document the full comparison. All new forecast/departure/validity arrays are checkpointed in the archive and published under the new run in `BOM_motion_evolution.nowcasts` and `nowcast_fields`.\n',
        'Review this oracle result before implementing any causal background predictor, smoothing rule or residual evolution. Experiments 1/2 and the original paper checkout remain unchanged.\n']
    document=ROOT/'docs/motion_evolution_experiment.md'
    with document.open('a') as f:f.write('\n'.join(lines))
    shutil.copy2(document,dest/'experiment_record.md')
    inventory={str(p.relative_to(dest)):sha256(p.read_bytes()).hexdigest() for p in dest.rglob('*') if p.is_file()}
    (dest/'artifacts.json').write_text(json.dumps(inventory,indent=2)+'\n')
    db=get_db(target_db='BOM_motion_evolution')
    db.runs.update_one({'_id':RUN},{'$set':dict(status='complete',completed_utc=now,analysis_archive=str(dest),
        artifact_manifest_sha256=sha256((dest/'artifacts.json').read_bytes()).hexdigest(),
        primary_mean_paired_correlation_difference=delta['mean'],results_scope='Retrospective oracle benchmark; not operational forecast skill')})
    print(json.dumps(dict(status='complete',analysis_archive=str(dest),models=s['models'],paired_delta=delta,
        positive_delta_fraction=s['positive_delta_fraction']),indent=2))


if __name__=='__main__':main()
