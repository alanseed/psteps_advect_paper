"""Offline rain-view maps and fixed-point diagnostics for hierarchical Experiment 1."""
import argparse
from datetime import datetime, timezone, timedelta
from hashlib import sha256
import csv
from io import BytesIO
import json
from pathlib import Path

import bson
from bson import json_util
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import cartopy.feature as cfeature
import logging
logging.getLogger('fontTools').setLevel(logging.WARNING)
from pysteps_param import get_db, get_rainfield_np
from pysteps_param.cli.rain_view import make_map_projection
from pysteps_param.rain_style import cmap,norm

from run_hierarchical_tracking import ARCHIVE,RUN,POINTS

ROOT=Path(__file__).resolve().parents[1]


def stats(values):
    a=np.asarray(values,float);a=a[np.isfinite(a)]
    return dict(n=len(a),mean=float(a.mean()) if len(a) else None,
        sd=float(a.std(ddof=1)) if len(a)>1 else None,
        median=float(np.median(a)) if len(a) else None,
        p95=float(np.quantile(a,.95)) if len(a) else None)


def series_fig(name,rows,destination):
    dt=np.array([r['time'] for r in rows]);point=[r['points'][name] for r in rows]
    get=lambda key:np.array([p.get(key) if p.get(key) is not None else np.nan for p in point],float)
    wet=np.array([p.get('rain_gt_1') is True for p in point]);rain=get('rain_mm_h')
    global_uv=np.array([[r['global_motion'].get(c) if r['global_motion']['credible'] else np.nan for c in ['u','v']] for r in rows],float)
    def draw(ax, z, **kwargs):
        tx=[];values=[]
        for i,t in enumerate(dt):
            if i and (t-dt[i-1]).total_seconds()>300:
                tx.append(dt[i-1]+timedelta(seconds=300));values.append(np.nan)
            tx.append(t);values.append(z[i])
        ax.plot(tx,values,**kwargs)
    full_times=[dt[0]+timedelta(seconds=300*i) for i in range(int((dt[-1]-dt[0]).total_seconds()/300)+1)]
    full_wet=np.zeros(len(full_times),bool)
    for t,w in zip(dt,wet):full_wet[int((t-dt[0]).total_seconds()/300)]=w
    fig,axes=plt.subplots(5,1,figsize=(10,9),sharex=True,gridspec_kw=dict(height_ratios=[1,1,1,1,.8]))
    for j,c in enumerate(['u','v']):
        z=get('hier_total_'+c)
        draw(axes[j],get('raw_total_'+c),color='.65',lw=.8,label='Uncompensated backward LK + OK')
        draw(axes[j],z,color='#0072B2',lw=.85,label='Hierarchical total')
        draw(axes[j],global_uv[:,j],color='black',ls='--',lw=.85,label='Global background')
        axes[j].scatter(dt[wet],z[wet],s=5,color='#0072B2',zorder=4)
        axes[j].set_ylabel(f'Total {c.upper()}\n(m s$^{{-1}}$)')
    for j,c in enumerate(['u','v']):
        z=get('hier_residual_'+c)
        draw(axes[j+2],get('raw_residual_'+c),color='.65',lw=.7,label='Subtract background after tracking')
        draw(axes[j+2],z,color='#D55E00',lw=.85,label='Compensate before tracking')
        axes[j+2].scatter(dt[wet],z[wet],s=5,color='#D55E00',zorder=4)
        axes[j+2].set_ylabel(f'Residual {c.upper()}\n(m s$^{{-1}}$)')
    draw(axes[4],get('raw_nearest_lk_km'),color='.65',lw=.7,label='Uncompensated')
    draw(axes[4],get('hier_nearest_lk_km'),color='#0072B2',lw=.8,label='Hierarchical')
    axes[4].set_ylabel('Nearest LK\n(km)');axes[4].set_ylim(bottom=0)
    for j,ax in enumerate(axes):
        ax.fill_between(full_times,0,1,where=full_wet,step='mid',transform=ax.get_xaxis_transform(),color='#56B4E9',alpha=.13,zorder=0,lw=0)
        ax.axhline(0,color='.75',lw=.5);ax.grid(alpha=.15)
        ax.text(.006,.94,f'({chr(97+j)})',transform=ax.transAxes,va='top',fontsize=9)
    axes[0].legend(frameon=False,loc='upper left',fontsize=7,ncol=3,bbox_to_anchor=(0,1.22))
    axes[2].legend(frameon=False,loc='upper left',fontsize=7,ncol=2,bbox_to_anchor=(0,1.22))
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=[0,12],tz=timezone.utc))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b\n%H:%M',tz=timezone.utc))
    axes[-1].set_xlabel('Time (UTC); shading and points: local rain > 1 mm h$^{-1}$')
    axes[-1].set_xlim(dt[0],dt[-1])
    row,col=POINTS[name]
    fig.suptitle(f'Experiment 1 — point {name}: current-origin backward LK (row {row}, column {col})',fontsize=11)
    fig.tight_layout(rect=(0,0,1,.97))
    for ext in ['png','pdf']:fig.savefig(destination/f'point_{name}_timeseries.{ext}',dpi=220)
    plt.close(fig)
    return point,wet,global_uv


def plot_maps(manifest,rows,slots,destination):
    db=get_db(target_db='BOM');domain=manifest['domain'];projection=make_map_projection(domain)
    xx=domain['start_x']+np.arange(domain['n_cols'])*domain['p_size']
    yy=domain['start_y']+np.arange(domain['n_rows'])*domain['p_size']
    by_index={r['index']:r for r in rows}
    for i in manifest['map_indices']:
        if i not in by_index or not (ARCHIVE/'pairs'/f'{i:04d}_sparse.npz').exists():continue
        r=by_index[i];rain,_=get_rainfield_np(db,slots[i]['current']['filename'],missing_as_nan=True)
        with np.load(ARCHIVE/'pairs'/f'{i:04d}_sparse.npz') as z:arrays=dict(z)
        fig,axes=plt.subplots(1,3,figsize=(13.5,4.8),subplot_kw=dict(projection=projection))
        for ax,(arm,quantity,title,key_speed) in zip(axes,[('raw','total','Uncompensated backward LK',20),
                ('hier','total','Hierarchical total',20),('hier','residual','Hierarchical residual',5)]):
            ax.set_extent(projection.bounds,crs=projection)
            mesh=ax.pcolormesh(xx,yy,rain,shading='auto',transform=projection,cmap=cmap,norm=norm)
            ax.add_feature(cfeature.COASTLINE.with_scale('10m'),edgecolor='.25',linewidth=.7)
            a=arrays[arm+'_accepted_mask'];xy=arrays[arm+'_xy'][a]
            vel=arrays[arm+'_'+quantity+'_forward_equivalent_m_s'][a]
            if len(xy):
                q=ax.quiver(domain['start_x']+xy[:,0]*1000,domain['start_y']+xy[:,1]*1000,
                    vel[:,0],vel[:,1],transform=projection,angles='xy',scale_units='xy',scale=1/900,
                    color='black',width=.003,zorder=5)
                ax.quiverkey(q,.12,-.08,key_speed,f'{key_speed} m/s',labelpos='E',coordinates='axes')
            for name,(row,col) in POINTS.items():
                x=domain['start_x']+col*1000;y=domain['start_y']+row*1000
                ax.plot(x,y,'+',ms=9,mew=1.8,color='#d000d0',transform=projection,zorder=7)
                ax.text(x+3500,y+3500,name,fontsize=9,color='#d000d0',transform=projection,zorder=8)
            gl=ax.gridlines(draw_labels=True,linewidth=.4,linestyle='--',alpha=.4)
            gl.top_labels=False;gl.right_labels=False;gl.xlabel_style={'size':7};gl.ylabel_style={'size':7}
            ax.set_title(f'{title}\n{len(xy)} supported vectors',fontsize=9)
        fig.subplots_adjust(left=.045,right=.88,bottom=.12,top=.84,wspace=.2)
        cax=fig.add_axes([.925,.21,.012,.57])
        fig.colorbar(mesh,cax=cax,label='Rain rate (mm/h)')
        g=r['global_motion']
        fig.suptitle(f'{r["time"].strftime("%d %b %Y %H:%M UTC")} — global U={g["u"]:.2f}, V={g["v"]:.2f} m/s',fontsize=11)
        for ext in ['png','pdf']:fig.savefig(destination/f'map_{i:04d}.{ext}',dpi=200)
        plt.close(fig)


def main(preview=False):
    manifest=json.loads((ARCHIVE/'manifest.json').read_text())
    rows=[json_util.loads(p.read_text()) for p in sorted((ARCHIVE/'pairs').glob('*.json'))]
    for r in rows:r['time']=r['valid_time'].replace(tzinfo=timezone.utc)
    rows.sort(key=lambda r:r['index'])
    slots=bson.BSON((ARCHIVE/'inputs.bson').read_bytes()).decode()['slots']
    if not preview and len(rows)!=manifest['planned_slots']:raise ValueError('Event incomplete; use --preview only for pilot')
    destination=ROOT/'figs'/('experiment1_hierarchical_preview' if preview else 'experiment1_hierarchical')
    destination.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
    summary=dict(run_id=RUN,status='preview' if preview else 'development_event_results',archive=str(ARCHIVE),
        slots=len(rows),data_pairs=sum(r['status']=='data' for r in rows),points={},alignment={},
        created_utc=datetime.now(timezone.utc).isoformat(),configuration_sha256=manifest['configuration_sha256'])
    for name in POINTS:
        point,wet,global_uv=series_fig(name,rows,destination)
        flat=[]
        for r,p in zip(rows,point):
            flat.append(dict(index=r['index'],valid_time_utc=r['time'].isoformat(),status=r['status'],
                global_u=r['global_motion'].get('u'),global_v=r['global_motion'].get('v'),**p))
        with (destination/f'point_{name}_timeseries.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)
        get=lambda key:np.array([p.get(key) if p.get(key) is not None else np.nan for p in point],float)
        summary['points'][name]={'wet_samples':int(wet.sum()),'components':{},'five_minute_changes':{},'lag_increments':{}}
        known=np.array([p.get('rain_mm_h') is not None for p in point])
        for arm in ['raw','hier']:
            for quantity in ['residual','total']:
                for c in ['u','v']:
                    key=f'{arm}_{quantity}_{c}';z=get(key)
                    summary['points'][name]['components'][key]=stats(z)
                    delta=np.diff(z)
                    regular=np.array([b['index']-a['index']==1 for a,b in zip(rows[:-1],rows[1:])])
                    summary['points'][name]['five_minute_changes'][key]={label:stats(delta[mask&regular]) for label,mask in
                        [('all',np.ones(len(delta),bool)),('both_wet',wet[:-1]&wet[1:]),
                         ('both_rain_le_1',known[:-1]&known[1:]&~wet[:-1]&~wet[1:])]}
                    summary['points'][name]['lag_increments'][key]={str(lag*5):stats(z[lag:]-z[:-lag])
                        for lag in [1,2,3,6,12,24,48] if len(z)>lag and not preview}
            summary['points'][name]['components'][arm+'_nearest_lk_km']=stats(get(arm+'_nearest_lk_km'))
    common=[r['metrics'] for r in rows if r['metrics'].get('common_pixels',0)>0]
    for arm in ['global','raw','hier']:
        summary['alignment'][arm]=stats([r[arm+'_alignment_mse_dbr'] for r in common])
    summary['alignment']['common_pair_count']=len(common)
    for arm in ['raw','hier']:
        summary[arm+'_accepted_supported']=stats([r['arms'][arm]['counts']['accepted_supported'] for r in rows if arm in r['arms']])
    match_counts=[];pair_errors=[];all_errors=[]
    for record in rows:
        path=ARCHIVE/'pairs'/f'{record["index"]:04d}_sparse.npz'
        if not path.exists():continue
        with np.load(path) as a:
            raw_indices=np.flatnonzero(a['raw_accepted_mask'])
            hier_indices=np.flatnonzero(a['hier_accepted_mask'])
            raw_lookup={tuple(a['raw_xy'][i]):i for i in raw_indices}
            matched=[(raw_lookup[tuple(a['hier_xy'][j])],j) for j in hier_indices if tuple(a['hier_xy'][j]) in raw_lookup]
            match_counts.append(len(matched))
            if matched:
                ii,jj=np.array(matched).T
                difference=a['hier_total_forward_equivalent_m_s'][jj]-a['raw_total_forward_equivalent_m_s'][ii]
                squared=np.sum(difference*difference,axis=1)
                pair_errors.append(float(np.sqrt(squared.mean())));all_errors.extend(squared.tolist())
    summary['matched_current_origins']=dict(common_supported_vectors_per_pair=stats(match_counts),
        per_pair_rms_velocity_difference_m_s=stats(pair_errors),
        pooled_vector_difference_rms_m_s=float(np.sqrt(np.mean(all_errors))) if all_errors else None,
        pooled_vector_count=len(all_errors),note='Descriptive agreement between estimators; not independent truth')
    if not preview:
        fig,axes=plt.subplots(2,2,figsize=(8,6),sharex=True,sharey=True)
        lag_rows=[]
        for row,name in enumerate(POINTS):
            for col,c in enumerate(['u','v']):
                ax=axes[row,col]
                for key,label,colour in [(f'raw_total_{c}','Uncompensated total','.6'),
                    (f'hier_total_{c}','Hierarchical total','#0072B2'),
                    (f'hier_residual_{c}','Hierarchical residual','#D55E00')]:
                    lagstats=summary['points'][name]['lag_increments'][key]
                    lag=np.array([float(v) for v in lagstats]);sd=[v['sd'] for v in lagstats.values()]
                    ax.loglog(lag,sd,'o-',ms=3,color=colour,label=label)
                    for t,v in lagstats.items():lag_rows.append(dict(point=name,component=c,series=key,lag_minutes=t,**v))
                ax.set_title(f'Point {name}: {c.upper()}');ax.grid(alpha=.2,which='both')
                ax.set_xlabel('Lag (min)');ax.set_ylabel('SD of component increment (m/s)')
        axes[0,0].legend(fontsize=7,frameon=False)
        fig.suptitle('Temporal increments at fixed Eulerian points; no fitted scaling law',fontsize=10)
        fig.tight_layout()
        for ext in ['png','pdf']:fig.savefig(destination/f'temporal_increments.{ext}',dpi=220)
        plt.close(fig)
        with (destination/'temporal_increments.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(lag_rows[0]));writer.writeheader();writer.writerows(lag_rows)
    plot_maps(manifest,rows,slots,destination)
    caption=('Experiment 1, July event: fresh current-origin backward LK without compensation and '
        'after global alignment of the preceding transformed rainfall image. Both arms use identical '
        'LK settings, outlier tests, strict endpoint and base-patch support rules, and Matérn/OK settings. '
        'Times label current images. Plotted components are forward-equivalent physical m/s; native '
        'tracking is toward the previous image. The subtraction-only residual subtracts the same global '
        'background after uncompensated tracking. Shading and points denote local rain strictly >1 mm/h. '
        'No temporal smoothing. Maps use rain-view make_map_projection and rain_style cmap/norm with '
        'Natural Earth 1:10m coastlines; arrows are supported sparse observations, not sampled dense grids. '
        'All map panels use the same velocity-to-arrow-length scale (15 minutes), with separate 20/5 m/s '
        'keys for total/residual panels. A/B locations are fixed from the prior rain-duration analysis. '
        'Missing motion remains missing. Nearest distances refer to current-image feature origins. '
        'Alignment MSE uses common finite support across all three methods and is descriptive, not '
        'independent transport truth or forecast skill. Base-patch checks do not certify the full LK pyramid.\n')
    (destination/'caption.txt').write_text(caption)
    summary['plot_source_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    summary['outputs']={p.name:sha256(p.read_bytes()).hexdigest() for p in destination.iterdir() if p.name!='summary.json'}
    (destination/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(destination=str(destination),slots=len(rows),data_pairs=summary['data_pairs'],alignment=summary['alignment']),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--preview',action='store_true')
    main(p.parse_args().preview)
