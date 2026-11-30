"""Experiment-1-style sparse-vector maps for the verified February replication."""
from datetime import datetime,timezone
from hashlib import sha256
import html
import inspect
import json
from pathlib import Path
import shutil
import subprocess
import zipfile
import bson
from bson import json_util
import numpy as np
import matplotlib.pyplot as plt
import plot_hierarchical_tracking as original
from run_hierarchical_february import ARCHIVE,RUN,ROOT

OUTPUT=ROOT/'figs/experiment4_february_motion_maps'

def checksum(path):return sha256(Path(path).read_bytes()).hexdigest()

def main():
    manifest=json.loads((ARCHIVE/'manifest.json').read_text())
    verification=json.loads((ARCHIVE/'verification.json').read_text())
    assert verification['status']=='passed'
    assert checksum(ARCHIVE/'inputs.bson')==manifest['input_snapshot_sha256']
    assert manifest['domain']['p_size']==1000
    rows=[json_util.loads(p.read_text()) for p in sorted((ARCHIVE/'pairs').glob('*.json'))]
    assert len(rows)==manifest['planned_slots']==209
    slots=bson.BSON((ARCHIVE/'inputs.bson').read_bytes()).decode()['slots']
    for r in rows:r['time']=r['valid_time'].replace(tzinfo=timezone.utc)
    # Keep all seven original February diagnostic snapshots; add fixed hourly
    # current-image times 00:00, 01:00 and 02:00 UTC through the convective phase.
    indices=sorted(set(manifest['map_indices']+[119,131,143]))
    selected=[]
    for i in indices:
        r=rows[i];assert r['index']==i and r['status']=='data'
        path=ARCHIVE/'pairs'/f'{i:04d}_sparse.npz'
        assert checksum(path)==r['payloads']['sparse']['sha256']
        with np.load(path) as a:
            counts={}
            for arm in ['raw','hier']:
                keep=a[arm+'_accepted_mask'];counts[arm]=int(keep.sum())
                assert counts[arm]==r['arms'][arm]['counts']['accepted_supported']
                assert np.isfinite(a[arm+'_xy'][keep]).all()
                for quantity in ['total','residual']:
                    assert np.isfinite(a[f'{arm}_{quantity}_forward_equivalent_m_s'][keep]).all()
        selected.append(dict(index=i,valid_time_utc=r['time'].isoformat(),accepted_supported_counts=counts,
            sparse_payload_sha256=r['payloads']['sparse']['sha256'],
            pair_checkpoint_sha256=checksum(ARCHIVE/'pairs'/f'{i:04d}.json'),
            global_u_m_s=r['global_motion']['u'],global_v_m_s=r['global_motion']['v']))
    OUTPUT.mkdir(exist_ok=True)
    # Reuse the original plotting function without altering its source or July outputs.
    # July's duration-selected A/B locations are not February event landmarks.
    original.ARCHIVE=ARCHIVE;original.POINTS={}
    map_manifest=dict(manifest,map_indices=indices)
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
    original.plot_maps(map_manifest,rows,slots,OUTPUT)
    for i in indices:
        for ext in ['png','pdf']:assert (OUTPUT/f'map_{i:04d}.{ext}').stat().st_size>1000
    subprocess.run(['pdfunite',*[str(OUTPUT/f'map_{i:04d}.pdf') for i in indices],
                    str(OUTPUT/'february_motion_maps.pdf')],check=True)
    caption=('10 February 2025 convective event, Experiment 1 map conventions. '
        'Left: uncompensated current-to-previous LK total velocity. Centre: hierarchical total '
        'velocity after accounting for the global background before tracking. Right: hierarchical '
        'residual velocity relative to that background. Black arrows are accepted, base-patch- '
        'and endpoint-supported sparse LK observations, not samples of an interpolated dense grid. '
        'All arrows show forward-equivalent physical velocity in m/s although tracking is backward '
        'from the current image. The same 900-second velocity-to-arrow-length scale is used in '
        'all panels, with 20 m/s total and 5 m/s residual keys. Titles report the current image '
        'time in UTC, original full-domain background U/V, and supported vector counts. '
        'Rain uses the existing rain-view projection and rain_style colours with 1:10m coastlines. '
        'No extra tracking, smoothing, thinning, interpolation or forecast calculations. '
        'Seven predeclared event snapshots are supplemented by 00:00, 01:00 and 02:00 UTC '
        'maps through the convective phase. July A/B point markers are omitted because those '
        'were selected from July rainfall duration and have not been selected for February.\n')
    (OUTPUT/'caption.txt').write_text(caption)
    cards='\n'.join(f'<section id="map-{r["index"]}"><h2>{html.escape(r["valid_time_utc"])} '
        f'(index {r["index"]})</h2><a href="map_{r["index"]:04d}.pdf">PDF</a>'
        f'<a href="map_{r["index"]:04d}.png"><img src="map_{r["index"]:04d}.png" '
        f'alt="LK, hierarchical total and residual motion at {html.escape(r["valid_time_utc"])}"></a></section>' for r in selected)
    page='<!doctype html><html lang="en"><meta charset="utf-8"><title>February motion maps</title><style>body{font:16px system-ui;margin:2rem auto;max-width:1600px;padding:0 1rem;background:#fafafa;color:#222}img{display:block;width:100%;height:auto}h2{font-size:1.1rem}section{margin:2rem 0}p{max-width:100ch;line-height:1.5}</style><h1>10 February: LK, hierarchical total and residual motion</h1><p>'+html.escape(caption)+'</p><p><a href="february_motion_maps.pdf">All maps as PDF</a> · <a href="motion_maps.zip">Download set</a></p>'+cards+'</html>'
    (OUTPUT/'index.html').write_text(page)
    summary=dict(run_id=RUN,created_utc=datetime.now(timezone.utc).isoformat(),source_archive=str(ARCHIVE),
        source_configuration_sha256=manifest['configuration_sha256'],source_manifest_sha256=checksum(ARCHIVE/'manifest.json'),
        source_verification_sha256=checksum(ARCHIVE/'verification.json'),selected=selected,
        panel_order=['raw_total','hier_total','hier_residual'],sparse_observations=True,
        arrow_displacement_seconds=900,coastline_scale='10m',july_point_markers=False,
        source_code_sha256={str(p):checksum(p) for p in [Path(__file__),Path(inspect.getfile(original))]},
        verification='all selected source payload hashes, indices, supported counts and finite plotted values passed')
    summary['outputs']={p.name:checksum(p) for p in OUTPUT.iterdir() if p.name not in ['summary.json','motion_maps.zip']}
    (OUTPUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with zipfile.ZipFile(OUTPUT/'motion_maps.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUTPUT.iterdir()):
            if p.name!='motion_maps.zip':z.write(p,arcname=p.name)
    now=datetime.now(timezone.utc)
    dest=ARCHIVE/('motion_maps_'+now.strftime('%Y%m%dT%H%M%SZ'));dest.mkdir()
    shutil.copytree(OUTPUT,dest/'figures');shutil.copy2(__file__,dest/Path(__file__).name)
    shutil.copy2(inspect.getfile(original),dest/'original_plot_source.py')
    record=ROOT/'docs/motion_evolution_experiment.md'
    entry=f'\n\n## Experiment 4 motion-vector maps — {now.strftime("%Y-%m-%d %H:%M:%S UTC")}\n\n'
    entry+='User requested the Experiment 1 LK, hierarchical-total and hierarchical-residual map set for the February case. Reused the original map function and verified February sparse payloads; no new motion estimates or forecasts. Ten snapshots: the seven run-manifest indices plus fixed 00:00, 01:00 and 02:00 UTC maps through the convective phase. The July A/B markers are omitted because their rainfall-duration selection applies to July.\n\n'
    entry+=caption+'\n| Index | Current-image valid time UTC | Supported LK | Supported hierarchical |\n| ---: | --- | ---: | ---: |\n'
    for r in selected:entry+=f'| {r["index"]} | {r["valid_time_utc"]} | {r["accepted_supported_counts"]["raw"]} | {r["accepted_supported_counts"]["hier"]} |\n'
    entry+=f'\nOutput `figs/experiment4_february_motion_maps`: individual PNG/PDF figures, combined `february_motion_maps.pdf`, gallery `index.html`, `motion_maps.zip`, caption and provenance summary. Review archive `{dest}`. Every selected sparse payload checksum, accepted-vector count and plotted finite velocity passed verification before rendering.\n'
    with record.open('a') as f:f.write(entry)
    shutil.copy2(record,dest/'experiment_record.md')
    inventory={str(p.relative_to(dest)):checksum(p) for p in dest.rglob('*') if p.is_file()}
    (dest/'artifacts.json').write_text(json.dumps(inventory,indent=2)+'\n')
    assert all(checksum(dest/p)==h for p,h in inventory.items())
    print(json.dumps(dict(status='complete',maps=len(indices),output=str(OUTPUT),archive=str(dest),selected=selected),indent=2))

if __name__=='__main__':main()
