"""Read BOM event rain and motion, select maximum wet duration, plot fixed-point series."""
import argparse
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
from io import BytesIO
import json
import shutil
from pathlib import Path

from bson import ObjectId, json_util
import gridfs
import matplotlib
matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from pyproj import CRS, Transformer
from pysteps_param import get_db, get_rainfield_np, make_nc_name
from pysteps_param.db.core.state_io import get_oflow_state

ROOT = Path(__file__).resolve().parents[1]
STORM = '6b02748b146d6af5e47fae42'
METHOD = 'dense_lucaskanade_1000_matern_ok_v1'
CONFIG = '947aa742033085e093fd43c45899c9f338a876574628b2e0c75be9c1f769ceab'


def stats(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if not len(a):
        return {'n': 0}
    return dict(n=len(a), mean=float(a.mean()), sd=float(a.std(ddof=1)) if len(a)>1 else None,
                median=float(np.median(a)), p05=float(np.quantile(a,.05)),
                p95=float(np.quantile(a,.95)), min=float(a.min()), max=float(a.max()))


def main(selection="global"):
    if selection not in ("global", "southwest"):
        raise ValueError(selection)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    prefix = 'e1_july_eulerian' + ('_southwest' if selection == 'southwest' else '')
    out = ROOT/'results'/(prefix+'_'+stamp)
    out.mkdir(parents=True, exist_ok=False)
    figdir = ROOT/'figs'
    db = get_db(target_db='BOM')
    event = db.storms.find_one({'_id': ObjectId(STORM)})
    domain = db.config.find_one({'kind': 'domain', 'name': event['domain']})
    step = timedelta(minutes=5)
    times = [event['start']+i*step for i in range(int((event['end']-event['start'])/step)+1)]
    names = [make_nc_name(event['domain'], event['product'], t, None, None) for t in times]
    shape = (domain['n_rows'], domain['n_cols'])
    rain = np.full((len(times), *shape), np.nan, dtype=np.float32)
    inventory = []
    for i, name in enumerate(names):
        r = db.field_catalogue.find_one({'filename': name})
        f = db.oflow_catalogue.find_one({'filename': name})
        inventory.append(dict(filename=name, rain=r, flow=f))
        if r and r['status'] in ('data', 'zero'):
            a, md = get_rainfield_np(db, name, missing_as_nan=True)
            assert a.shape == shape and md['units'] == 'mm/h'
            rain[i] = a
        if i % 150 == 0:
            print('Rain', i, '/', len(times), flush=True)
    wet = np.isfinite(rain) & (rain > 1.)
    counts = wet.sum(axis=0)
    coverage = np.isfinite(rain).sum(axis=0)
    selection_bounds = None
    selection_mask = np.ones(shape, dtype=bool)
    if selection == 'southwest':
        selection_bounds = dict(x_min_km=-85, x_max_km=-25, y_min_km=-125, y_max_km=-80)
        grid_y, grid_x = np.indices(shape)
        grid_x = (domain['start_x']+grid_x*domain['p_size'])/1000
        grid_y = (domain['start_y']+grid_y*domain['p_size'])/1000
        selection_mask = ((grid_x >= -85)&(grid_x <= -25)&(grid_y >= -125)&(grid_y <= -80))
    ties = np.argwhere(selection_mask & (counts == counts[selection_mask].max()))
    # Deterministic tie rule fixed before motion extraction: smallest row then column.
    row, col = map(int, ties[0])
    assert counts[row,col] == wet[:,row,col].sum()
    x = domain['start_x'] + col*domain['p_size']
    y = domain['start_y'] + row*domain['p_size']
    lon, lat = Transformer.from_crs(CRS.from_wkt(domain['projection']['epsg']), 4326,
                                   always_xy=True).transform(x,y)
    fs = gridfs.GridFS(db.client.BOM_advection, collection='sparse_oflow')
    uv = np.full((len(times),2), np.nan)
    distance = np.full(len(times), np.nan)
    rows = []
    for i, (t, name, inv) in enumerate(zip(times, names, inventory)):
        doc = inv['flow']
        pair = None
        n = 0
        if doc:
            md = doc['metadata']
            assert md['optical_flow_method'] == METHOD
            assert md['configuration_sha256'] == CONFIG
            pair = db.client.BOM_advection.pairs.find_one({'_id': md['research_reference']['pair_id']})
            assert pair['valid_time'] == t and pair['storm_id'] == STORM
            inv['pair'] = pair
            if pair['outcome'] == 'vectors':
                raw = fs.get(pair['payload_id']).read()
                assert sha256(raw).hexdigest() == pair['payload_sha256'] == md['research_reference']['payload_sha256']
                with np.load(BytesIO(raw), allow_pickle=False) as a:
                    xy = a['xy'][~a['outlier_mask']]
                    projected = a['projected_xy_m'][~a['outlier_mask']]
                n = len(xy)
                d = np.linalg.norm(xy - [col,row], axis=1)*domain['p_size']/1000
                distance[i] = d.min()
                # Independently check grid-coordinate distance against projected metres.
                np.testing.assert_allclose(d, np.linalg.norm(projected-[x,y],axis=1)/1000, atol=1e-10)
            if doc['status'] == 'data':
                field, _ = get_oflow_state(db, name, expected_method=METHOD,
                                           expected_configuration_sha256=CONFIG)
                assert field.shape == (2,*shape) and n > 0
                uv[i] = field[:,row,col]
        r = float(rain[i,row,col])
        rows.append(dict(valid_time_utc=t.replace(tzinfo=timezone.utc).isoformat(),
            rain_mm_h=r if np.isfinite(r) else None,
            rain_gt_1=bool(wet[i,row,col]) if np.isfinite(r) else None,
            u_m_s=float(uv[i,0]) if np.isfinite(uv[i,0]) else None,
            v_m_s=float(uv[i,1]) if np.isfinite(uv[i,1]) else None,
            nearest_accepted_lk_km=float(distance[i]) if np.isfinite(distance[i]) else None,
            accepted_vectors=n, flow_status=doc['status'] if doc else 'uncatalogued',
            flow_missing_reason=doc.get('reason') if doc else 'uncatalogued',
            actual_interval_seconds=pair.get('actual_interval_seconds') if pair else None))
        if i % 150 == 0:
            print('Motion', i, '/', len(times), flush=True)
    csvpath = figdir/(prefix+'_timeseries.csv')
    with csvpath.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    (out/'inventory.json').write_text(json_util.dumps(dict(event=event,domain=domain,slots=inventory), indent=2))
    (out/'analysis_source.py').write_bytes(Path(__file__).read_bytes())
    np.savez_compressed(out/'rain_occurrence.npz', wet_count=counts, valid_count=coverage,
                        wet_duration_hours=counts/12, selected_row=row, selected_col=col,
                        tied_maximum_rows_cols=ties)
    w = wet[:,row,col]
    known = np.isfinite(rain[:,row,col])
    dt = np.array([t.replace(tzinfo=timezone.utc) for t in times])
    plt.rcParams.update({'font.size':9, 'pdf.fonttype':42})
    fig, axes = plt.subplots(4,1,figsize=(9,7.3),sharex=True,
                             gridspec_kw={'height_ratios':[1,1,.85,.7]})
    series = [uv[:,0],uv[:,1],distance,rain[:,row,col]]
    labels = ['$U$ (m s$^{-1}$)', '$V$ (m s$^{-1}$)', 'Nearest LK\n(km)', 'Rain rate\n(mm h$^{-1}$)']
    for j,(ax,z,label) in enumerate(zip(axes,series,labels)):
        ax.plot(dt,z,color='0.35',lw=.8,label='All available times')
        ax.scatter(dt[w],z[w],s=5,color='#0072B2',zorder=3,label='Local rain > 1 mm h$^{-1}$')
        ax.set_ylabel(label)
        ax.text(.008,.94,f'({chr(97+j)})',transform=ax.transAxes,va='top')
        ax.grid(alpha=.17)
        # Each marked observation represents one five-minute slot, centred at nominal time.
        for t in dt[w]:
            ax.axvspan(t-step/2,t+step/2,color='#56B4E9',alpha=.10,lw=0,zorder=0)
        if j < 2:
            ax.axhline(0,color='0.7',lw=.6)
    axes[0].legend(frameon=False,loc='upper right',ncol=2,fontsize=8)
    axes[2].set_ylim(bottom=0)
    axes[3].axhline(1,color='black',ls='--',lw=.7)
    axes[3].set_ylim(bottom=0)
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=[0,12],tz=timezone.utc))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b\n%H:%M',tz=timezone.utc))
    axes[-1].set_xlabel('Time (UTC)')
    axes[-1].set_xlim(dt[0],dt[-1])
    fig.suptitle(f'Fixed Eulerian point: {lat:.3f}°, {lon:.3f}°; rain > 1 mm h$^{{-1}}$ for {counts[row,col]/12:.2f} h')
    fig.tight_layout()
    outputs = [csvpath]
    for ext in ['png','pdf']:
        p = figdir/(prefix+'_timeseries.'+ext); fig.savefig(p,dpi=250); outputs.append(p)
    plt.close(fig)
    from plot_e1_july_duration_map import draw_duration_map
    if selection == 'southwest':
        original_summary_path = figdir/'e1_july_eulerian_summary.json'
        original_summary = json.loads(original_summary_path.read_text())
        backup = out/'before_second_point'
        backup.mkdir()
        for name in ['e1_july_eulerian_rain_duration.png','e1_july_eulerian_rain_duration.pdf',
                     'e1_july_eulerian_summary.json','e1_july_eulerian_caption.txt']:
            shutil.copy2(figdir/name, backup/name)
        primary = original_summary['selected_point']
        map_outputs, coastline = draw_duration_map(domain, counts, coverage,
            primary['row'], primary['column'], figdir, second_point=(row,col))
    else:
        map_outputs, coastline = draw_duration_map(domain, counts, coverage, row, col, figdir)
    outputs.extend(map_outputs)
    summary = dict(storm_id=STORM,first_utc=rows[0]['valid_time_utc'],last_utc=rows[-1]['valid_time_utc'],
        time_slots=len(times),selection=selection,selection_bounds_km=selection_bounds,selected_point=dict(row=row,column=col,x_m=x,y_m=y,longitude=lon,latitude=lat,
        wet_samples=int(counts[row,col]),wet_duration_hours=float(counts[row,col]/12),
        valid_rain_samples=int(coverage[row,col]),tied_maxima=ties.tolist(),tie_rule='smallest row, then column'),
        domain_valid_count_range=[int(coverage.min()),int(coverage.max())],method=METHOD,
        configuration_sha256=CONFIG,database_writes=False,archive=str(out),
        coastline=coastline,variability={},adjacent_five_minute_changes={},source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    for label,mask in [('all',known),('rain_gt_1',w),('rain_le_1',known&~w)]:
        summary['variability'][label]={k:stats(z[mask]) for k,z in zip(['u_m_s','v_m_s','nearest_lk_km'],series[:3])}
    for label,mask in [('all',np.ones(len(times)-1,bool)),('both_rain_gt_1',w[1:]&w[:-1]),
                       ('both_rain_le_1',known[1:]&known[:-1]&~w[1:]&~w[:-1])]:
        changes=np.diff(uv,axis=0)
        summary['adjacent_five_minute_changes'][label]={k:stats(z[mask]) for k,z in
            [('delta_u_m_s',changes[:,0]),('delta_v_m_s',changes[:,1]),
             ('vector_change_m_s',np.linalg.norm(changes,axis=1))]}
    caption=(f'Fixed-point Eulerian apparent rainfall motion during {rows[0]["valid_time_utc"]} to '
        f'{rows[-1]["valid_time_utc"]}. The 1 km grid point at row {row}, column {col} '
        f'({lat:.5f}, {lon:.5f}; projected x={x/1000:.1f}, y={y/1000:.1f} km) maximises '
        f'the number of five-minute fields with rain strictly greater than 1 mm/h: '
        f'{counts[row,col]} occurrences, equivalent to {counts[row,col]/12:.2f} h. '
        f'Selection uses rain only within {selection_bounds if selection_bounds else "the entire domain"}; ties use smallest row then column. Panels show projected U, V, '
        'distance to the nearest accepted sparse LK vector origin, and local rain rate. '
        'Blue points and pale shading identify wet observations; grey lines connect consecutive available samples. '
        'Dense velocities are the stored Matérn ordinary-kriging reconstruction, in physical m/s, '
        'without temporal smoothing. Sparse distances use accepted feature origins on the preceding image, '
        'matching the spatial coordinates used for interpolation; times label the current image of each pair. '
        'The first motion pair is unavailable and remains missing. Missing rain is never counted as dry. '
        'Wet duration means occurrence count times five minutes, not measured continuous rain duration. '
        'Wet/dry summaries are descriptive: the groups occur at different event times and are serially correlated; '
        'they do not isolate a causal rain effect or measure velocity accuracy. The accompanying duration map '
        'shows the selected point on the original BOM database 1 km analysis grid. No database writes.\n')
    p=figdir/(prefix+'_caption.txt');p.write_text(caption);outputs.append(p)
    summary['outputs']={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in outputs}
    summary['inventory_sha256']=sha256((out/'inventory.json').read_bytes()).hexdigest()
    for p in [out/'summary.json',figdir/(prefix+'_summary.json')]:
        p.write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    if selection == 'southwest':
        caption_path = figdir/'e1_july_eulerian_caption.txt'
        caption_path.write_text(caption_path.read_text().rstrip()+
            f'\nThe duration map marks A, the original offshore maximum (39 h), and B, the '
            f'southwestern-patch maximum ({counts[row,col]/12:g} h), at projected '
            f'x={x/1000:g}, y={y/1000:g} km. B is selected within x=[-85,-25], '
            'y=[-125,-80] km, independently of its motion time series.\n')
        for path in map_outputs+[caption_path]:
            original_summary['outputs'][str(path.relative_to(ROOT))] = sha256(path.read_bytes()).hexdigest()
        original_summary['second_point_revision'] = dict(archive=str(out),
            selected_point=summary['selected_point'],selection_bounds_km=selection_bounds,
            backup=str(backup),map_script_sha256=sha256((ROOT/'scripts/plot_e1_july_duration_map.py').read_bytes()).hexdigest())
        original_summary_path.write_text(json.dumps(original_summary,indent=2,allow_nan=False)+'\n')
        shutil.copy2(ROOT/'scripts/plot_e1_july_duration_map.py',out/'map_source.py')
    print(json.dumps(summary,indent=2),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--selection', choices=['global','southwest'], default='global')
    main(parser.parse_args().selection)
