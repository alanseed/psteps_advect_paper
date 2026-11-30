"""Freeze verified Experiment 2 results and append the chronological record."""
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil
from pysteps_param import get_db
from run_residual_transport import ARCHIVE,ROOT,RUN,CONFIG
from analyse_residual_transport import OUTPUT


def main():
    s=json.loads((OUTPUT/'summary.json').read_text());v=json.loads((ARCHIVE/'verification.json').read_text())
    assert v['status']=='passed' and s['scored_issues']==v['scored_issues']
    for name,digest in s['outputs'].items():assert sha256((OUTPUT/name).read_bytes()).hexdigest()==digest
    now=datetime.now(timezone.utc);dest=ARCHIVE/('analysis_'+now.strftime('%Y%m%dT%H%M%SZ'));dest.mkdir()
    shutil.copytree(OUTPUT,dest/'figures')
    for name in ['analyse_residual_transport.py','verify_residual_transport.py','record_residual_transport_results.py']:
        shutil.copy2(ROOT/'scripts'/name,dest/name)
    for name in ['e2_residual_transport_pilot.log','e2_residual_transport_full.log','e2_residual_transport_verify.log','e2_residual_transport_analysis.log']:
        path=Path('/tmp')/name
        if path.exists():shutil.copy2(path,dest/name)
    manifest=json.loads((ARCHIVE/'manifest.json').read_text())
    lines=[f'\n\n## Experiment 2 results — {now.strftime("%Y-%m-%d %H:%M:%S UTC")}\n',
        '### Completed experiment and verification\n',
        f'Run `{RUN}` completed. Frozen archive: `{ARCHIVE}`; review snapshot: `{dest}`. Configuration SHA-256: `{manifest["configuration_sha256"]}`.\n',
        f'{s["planned_issues"]} planned issue times, {s["scored_issues"]} paired correlation cases; excluded issue indices: {s["unavailable_issues"]}. Issue 0 has missing initial motion. Rainfall forecasts are advection only and causal: no observed future motion, rainfall evolution or marginal adjustment. Primary verification is spatial Pearson correlation in rain rate at exactly +60 minutes, including dry pixels on a common valid mask across all three methods.\n',
        f'Seven synthetic controls and all seven 60 s versus 30 s timestep gates passed before the main run. All published forecast payload hashes, local files, source identities and configuration hashes passed verification. NumPy covariance-based correlation recomputation differs from saved scores by at most {v["score_recomputation_max_absolute_error"]:.3g}. Native pySTEPS departures independently agree with stored frozen and moving-frame paths at indices 1, 385 and 797 within float32 map-rounding tolerance. There are no orphan new-run payloads; the Experiment 1 run remains complete and unchanged.\n',
        '### Primary rain-rate correlation results\n',
        '| Forecast model | Mean spatial correlation | Median |\n','| --- | ---: | ---: |\n']
    for name,label in [('background_only','Background only'),('frozen_total','Frozen total motion'),('transported_residual','Background-transported residual')]:
        x=s['models'][name];lines.append(f'| {label} | {x["mean"]:.6f} | {x["median"]:.6f} |\n')
    d=s['paired_delta'];area=s['common_fraction']
    lines += [f'\nPaired correlation difference (transported minus frozen): mean {d["mean"]:+.6f}, median {d["median"]:+.6f}, range {d["min"]:+.6f} to {d["max"]:+.6f}. Transported correlation is higher in {s["positive_delta_fraction"]*100:.2f}% of paired cases. These are correlation points, not percentages of skill.\n',
        f'Common valid area: mean {area["mean"]*100:.2f}%, minimum {area["min"]*100:.2f}%, maximum {area["max"]*100:.2f}% of the 250 by 250 grid. Each issue uses the identical pixel subset for all methods; gray regions in example maps are excluded from all scores.\n',
        '### Temporal consistency\n',
        '| Six-hour UTC block start | Cases | Mean transported-minus-frozen correlation | Fraction positive |\n',
        '| --- | ---: | ---: | ---: |\n']
    area_lines=['\nModel-specific valid coverage (before intersection) is also recorded: ']
    area_lines.append('; '.join(f"{name}: mean {stats['mean']*100:.2f}%" for name,stats in s['valid_fraction_per_model'].items())+'. Common-support correlation does not score the additional area unavailable to a model.\n')
    # Insert coverage details before temporal summaries, without changing the primary mask.
    position=next(i for i,line in enumerate(lines) if line=='### Temporal consistency\n')
    lines[position:position]=area_lines
    for b in s['six_hour_blocks']:
        lines.append(f'| {b["block_start_utc"]} | {b["n"]} | {b["mean_delta"]:+.6f} | {b["positive_fraction"]*100:.1f}% |\n')
    sign='higher' if d['mean']>0 else 'lower'
    lines += ['\n### Interpretation and limits\n',
        f'For this event and the prescribed models, transporting the residual gives {sign} mean +60 minute rain-rate correlation than holding the same total field fixed on the ground. This is the measured result of the paired comparison, not evidence that all residual structures are material tracers or that one model is universally optimal. Inspect block summaries and individual cases for temporal variation.\n',
        'All three models freeze the issue-time global vector for the hour. The transported model is v(x,tau)=G0+w0(x-G0*tau), evaluated through translating-frame trajectories; it includes no intrinsic residual evolution. Trajectories use 60 one-minute midpoint steps and one final rainfall sample, not a single local-vector shift and not 12 repeated rain-image resamplings. Domain loss and unknown incoming motion/rainfall remain missing.\n',
        'Forecasts are issued every five minutes and verify one hour later, so the cases overlap and are serially dependent. Six-hour blocks are descriptive, not independent replicate storms. This single July event is a development evaluation, without fitted forecast parameters; it is not a multi-event independent validation. Correlation measures spatial association and does not diagnose uniform intensity bias. No significance test treating all cases as independent has been applied.\n',
        '### Artifacts and next decision\n',
        'Review `figs/experiment2_residual_transport/correlation_timeseries.png`, `paired_comparison.png`, and the three prespecified `nowcast_case_NNNN.png` panels (with PDF companions). `per_issue_scores.csv` contains every planned issue, exact target time, common coverage and scores; `six_hour_blocks.csv`, `summary.json` and `caption.txt` preserve the summaries and score definition. Forecasts, departure maps and validity masks are frozen in the external archive and new `BOM_motion_evolution.nowcasts`/`nowcast_fields` records.\n',
        'Review these results before changing the residual model, tuning lead-dependent evolution or extending to another event population. Experiment 1 and the original paper checkout remain unchanged.\n']
    document=ROOT/'docs/motion_evolution_experiment.md'
    with document.open('a') as stream:stream.write('\n'.join(lines))
    shutil.copy2(document,dest/'experiment_record.md')
    inventory={str(p.relative_to(dest)):sha256(p.read_bytes()).hexdigest() for p in dest.rglob('*') if p.is_file()}
    (dest/'artifacts.json').write_text(json.dumps(inventory,indent=2)+'\n')
    db=get_db(target_db='BOM_motion_evolution');db.runs.update_one({'_id':RUN},{'$set':dict(status='complete',completed_utc=now,
        analysis_archive=str(dest),artifact_manifest_sha256=sha256((dest/'artifacts.json').read_bytes()).hexdigest(),
        primary_mean_paired_correlation_difference=d['mean'],results_scope='Single July event; serially dependent issue times')})
    print(json.dumps(dict(status='complete',analysis_archive=str(dest),models=s['models'],paired_delta=d,
        positive_delta_fraction=s['positive_delta_fraction']),indent=2))


if __name__=='__main__':main()
