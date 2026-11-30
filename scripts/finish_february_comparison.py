"""Verify, archive and append the unchanged February replication results."""
from datetime import datetime,timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from pysteps_param import get_db

ROOT=Path(__file__).resolve().parents[1]
BASE=Path.home()/'data/alan/psteps_advect_data/runs/motion_evolution'
E1='e4_hierarchical_february10_v1'
DOC=ROOT/'docs/motion_evolution_experiment.md'

def call(script):
    with (BASE/(script+'.log')).open('w') as log:
        subprocess.run([sys.executable,str(ROOT/'scripts'/script)],stdout=log,stderr=subprocess.STDOUT,check=True)
    print('Passed',script,flush=True)

def archive(run,output=None):
    path=BASE/run
    v=json.loads((path/'verification.json').read_text());assert v['status']=='passed'
    dest=path/('review_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'));dest.mkdir()
    for name in ['manifest.json','verification.json','convergence.json','execution.json']:
        if (path/name).exists():shutil.copy2(path/name,dest/name)
    if output:
        folder=ROOT/'figs'/output
        s=json.loads((folder/'summary.json').read_text())
        for name,h in s['outputs'].items():assert sha256((folder/name).read_bytes()).hexdigest()==h
        shutil.copytree(folder,dest/'figures')
    for p in (ROOT/'scripts').glob('*february*.py'):shutil.copy2(p,dest/p.name)
    for p in BASE.glob('*february*.py.log'):shutil.copy2(p,dest/p.name)
    p=Path('/tmp/e4_hierarchical_february.log')
    if p.exists():shutil.copy2(p,dest/p.name)
    shutil.copy2(DOC,dest/'experiment_record.md')
    pdf=ROOT/'docs/2006-QJRMS-Bowler-STEPS.pdf';shutil.copy2(pdf,dest/pdf.name)
    inventory={str(p.relative_to(dest)):sha256(p.read_bytes()).hexdigest() for p in dest.rglob('*') if p.is_file()}
    (dest/'artifacts.json').write_text(json.dumps(inventory,indent=2)+'\n')
    get_db(target_db='BOM_motion_evolution').runs.update_one({'_id':run},{'$set':dict(status='complete',completed_utc=datetime.now(timezone.utc),analysis_archive=str(dest),artifact_manifest_sha256=sha256((dest/'artifacts.json').read_bytes()).hexdigest())})
    print('Archived and complete',run,flush=True)

def main():
    call('verify_hierarchical_february.py');archive(E1)
    jobs=[]
    for kind in ['transport','oracle']:
        log=(BASE/f'run_february_{kind}.py.log').open('w')
        proc=subprocess.Popen([sys.executable,str(ROOT/f'scripts/run_february_{kind}.py')],stdout=log,stderr=subprocess.STDOUT)
        jobs.append((kind,proc,log))
    summaries={}
    for kind,proc,log in jobs:
        rc=proc.wait();log.close()
        if rc:raise RuntimeError(f'{kind} runner failed; inspect archived log')
        call(f'verify_february_{kind}.py');call(f'analyse_february_{kind}.py')
        field='residual_transport' if kind=='transport' else 'oracle_background'
        run=f'e4_{field}_february10_v1';output=f'experiment4_february_{field}'
        summaries[kind]=json.loads((ROOT/'figs'/output/'summary.json').read_text())
        # Controls must be verified, archived and marked complete before oracle verification.
        archive(run,output)
    now=datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    lines=[f'\n\n## Experiment 4 verified results — {now}\n',
        'The full 10 February convective-case replication is complete. No no-advection persistence test was added. The July numerical motion/transport modules are unchanged. Fresh hierarchical backward tracking provides 207 available pairs out of 209; noncredible/missing backgrounds remain unavailable. All 19 existing synthetic controls passed. Both comparisons passed all seven unchanged 60-versus-30-second convergence gates.\n',
        '| Comparison | Paired cases | Frozen total mean correlation | Alternative mean correlation | Mean paired difference | Alternative higher | Mean common area |\n',
        '| --- | ---: | ---: | ---: | ---: | ---: | ---: |\n']
    for kind,alt,label in [('transport','transported_residual','Transport residual with background'),('oracle','oracle_total','Analysed future background; fixed residual')]:
        s=summaries[kind];d=s['paired_delta'];v=json.loads((BASE/f'e4_{"residual_transport" if kind=="transport" else "oracle_background"}_february10_v1'/'verification.json').read_text())
        lines.append(f'| {label} | {s["scored_issues"]} | {s["models"]["frozen_total"]["mean"]:.6f} | {s["models"][alt]["mean"]:.6f} | {d["mean"]:+.6f} | {s["positive_delta_fraction"]*100:.2f}% | {s["common_fraction"]["mean"]*100:.2f}% |\n')
    lines+=['\nEach row uses its original within-comparison common mask and eligibility. Differences between the frozen-total means in the two rows reflect those masks/cohorts; compare alternatives only within a row. Correlations include dry rain-rate pixels; no missing inflow is treated as dry.\n']
    for kind in ['transport','oracle']:
        s=summaries[kind];field='residual_transport' if kind=='transport' else 'oracle_background';path=BASE/f'e4_{field}_february10_v1';v=json.loads((path/'verification.json').read_text());manifest=json.loads((path/'manifest.json').read_text())
        lines += [f'\n### {kind.capitalize()} comparison detail\n',f'Run `{path.name}`; configuration SHA-256 `{manifest["configuration_sha256"]}`. {s["planned_issues"]} issues planned; {s["scored_issues"]} scored. Unavailable/undefined indices: {s["unavailable_issues"]}. Median paired difference {s["paired_delta"]["median"]:+.6f}, range {s["paired_delta"]["min"]:+.6f} to {s["paired_delta"]["max"]:+.6f}.\n',
            '| Model | Mean rain-rate correlation | Median | Mean model valid area |\n','| --- | ---: | ---: | ---: |\n']
        for name,m in s['models'].items():lines.append(f'| {name} | {m["mean"]:.6f} | {m["median"]:.6f} | {s["valid_fraction_per_model"][name]["mean"]*100:.2f}% |\n')
        lines+=['\n| Six-hour issue block start UTC | Cases | Mean paired difference | Fraction positive |\n','| --- | ---: | ---: | ---: |\n']
        for b in s['six_hour_blocks']:lines.append(f'| {b["block_start_utc"]} | {b["n"]} | {b["mean_delta"]:+.6f} | {b["positive_fraction"]*100:.1f}% |\n')
        lines+=[f'\nIndependent NumPy covariance recomputation checked every published correlation (maximum absolute error {v["score_recomputation_max_absolute_error"]:.3g}); all local and MongoDB payload hashes passed, and native pySTEPS trajectory checks passed at indices 1, 110 and 196. No orphan run payloads. Review figures, PDF versions, per-valid-time CSV, descriptive six-hour blocks, caption and summary are in `figs/experiment4_february_{field}`. All forecast/departure/validity arrays are checkpointed under `{path}` and published to `BOM_motion_evolution`.\n']
    s=summaries['oracle']
    oracle_checks=json.loads((BASE/'e4_oracle_background_february10_v1'/'verification.json').read_text())
    lines += [f'\nAll {oracle_checks["frozen_control_forecasts_exactly_match_experiment2"]} available oracle-comparison frozen controls exactly match their causal-comparison forecast arrays, validity and departure maps; their correlations are independently rescored on the oracle comparison mask. Its background-only mean gain is {s["oracle_background_only_minus_frozen_background_only"]["mean"]:+.6f}. The noncredible background at slot 94 excludes oracle issue windows 82–94, as well as initial slot 0. No background was recomputed from a forecast footprint.\n',
        '### Interpretation and limits\n',
        'These are two individual events, with strongly overlapping five-minute forecast cases; six-hour block summaries are descriptive. No significance claim assumes independent issue times. The retrospective oracle deliberately uses future rainfall-derived background analyses and retains the initial residual. It is a conditional motion experiment, not an operational forecast or strict upper bound on every possible motion model. Correlation diagnoses spatial association and is insensitive to uniform intensity scaling. Bowler et al. (2006), section 5(a), provides the appropriate related comparison, with the smoothing and metric differences recorded above.\n']
    import re
    entry='\n'.join(lines)
    while re.search(r'(?m)(^\|[^\n]*\n)\n(?=\|)',entry):
        entry=re.sub(r'(?m)(^\|[^\n]*\n)\n(?=\|)',r'\1',entry)
    with DOC.open('a') as f:f.write(entry)
    # Final coherent record snapshot after both run-specific reviews are banked.
    dest=BASE/('e4_february_comparison_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'));dest.mkdir()
    shutil.copy2(DOC,dest/'experiment_record.md');shutil.copy2(__file__,dest/Path(__file__).name)
    for kind,s in summaries.items():(dest/(kind+'_summary.json')).write_text(json.dumps(s,indent=2)+'\n')
    print(json.dumps({k:dict(models=s['models'],paired_delta=s['paired_delta'],n=s['scored_issues']) for k,s in summaries.items()},indent=2),flush=True)

if __name__=='__main__':main()
