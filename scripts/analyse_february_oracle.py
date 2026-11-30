"""Retrospective oracle-background +60 minute rain-rate comparison."""
from datetime import datetime,timezone
from hashlib import sha256
import csv
import json
from pathlib import Path
import shutil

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
from pysteps_param import get_db
from pysteps_param_bom_cases.event_lk import FieldCache
from pysteps_param.cli.rain_view import make_map_projection
from pysteps_param.rain_style import cmap,norm
from run_february_oracle import ARCHIVE,SOURCE,ROOT,RUN,CONFIG,MODELS

OUTPUT=ROOT/'figs/experiment4_february_oracle_background'


def describe(values):
    z=np.array(values,float);z=z[np.isfinite(z)]
    return dict(n=len(z),mean=float(z.mean()) if len(z) else None,median=float(np.median(z)) if len(z) else None,
        sd=float(z.std(ddof=1)) if len(z)>1 else None,min=float(z.min()) if len(z) else None,max=float(z.max()) if len(z) else None)


def save(fig,name):
    for ext in ['png','pdf']:fig.savefig(OUTPUT/(name+'.'+ext),dpi=220)
    plt.close(fig)


def main():
    records=[json_util.loads(p.read_text()) for p in sorted((ARCHIVE/'cases').glob('*.json'))]
    assert len(records)==197,'Main run must finish before analysis'
    OUTPUT.mkdir(exist_ok=True)
    scored=[r for r in records if r['status']=='scored'];assert len(scored)>0
    dates=[r['target_time'].replace(tzinfo=timezone.utc) for r in records]
    values={name:np.array([r['scores'][name]['correlation'] if r['status']=='scored' else np.nan for r in records]) for name in MODELS}
    delta=values['oracle_total']-values['frozen_total']
    common=np.array([r.get('common_fraction',np.nan) for r in records])
    summary=dict(run_id=RUN,created_utc=datetime.now(timezone.utc).isoformat(),planned_issues=len(records),
        scored_issues=len(scored),unavailable_issues=[r['index'] for r in records if r['status']!='scored'],
        primary_score='spatial Pearson correlation of rain rate (mm/h) at +3600 s',
        models={name:describe(values[name]) for name in MODELS},paired_delta=describe(delta),
        positive_delta_fraction=float(np.mean(delta[np.isfinite(delta)]>0)),
        negative_delta_fraction=float(np.mean(delta[np.isfinite(delta)]<0)),common_fraction=describe(common),
        valid_fraction_per_model={name:describe([r['valid_fraction_per_model'][name] for r in scored]) for name in MODELS},
        source_future_motion_used=True,retrospective_oracle_benchmark=True,case_stride_minutes=5,forecast_lead_minutes=60,time_series_axis='verification_valid_time_UTC',
        interpretation='Single replication event; overlapping cases are serially dependent')
    table=[]
    for r in records:
        row=dict(index=r['index'],issue_time_utc=r['issue_time'].replace(tzinfo=timezone.utc).isoformat(),
            target_time_utc=r['target_time'].replace(tzinfo=timezone.utc).isoformat(),status=r['status'],reason=r['reason'],
            common_pixels=r.get('common_pixels'),common_fraction=r.get('common_fraction'),
            observed_wet_fraction_common=r.get('observed_wet_fraction_common'))
        for name in MODELS:row[name+'_correlation']=r['scores'].get(name,{}).get('correlation')
        row['oracle_minus_frozen']=r.get('delta_correlation_oracle_minus_frozen')
        table.append(row)
    with (OUTPUT/'per_issue_scores.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(table[0]));writer.writeheader();writer.writerows(table)
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
    fig,axes=plt.subplots(3,1,figsize=(10,7.5),sharex=True,gridspec_kw=dict(height_ratios=[1.5,1,.65]))
    for name,label,colour,style in [('frozen_background','Frozen background only','.65','--'),
            ('oracle_background','Analysed background only','.3',':'),
            ('frozen_total','Frozen total','#0072B2','-'),('oracle_total','Analysed background + fixed residual','#D55E00','-')]:
        axes[0].plot(dates,values[name],lw=.8,color=colour,ls=style,label=label)
    axes[0].set_ylabel('Rain-rate correlation\nat +60 min');axes[0].legend(frameon=False,ncol=2,fontsize=8)
    axes[1].plot(dates,delta,color='black',lw=.65)
    axes[1].fill_between(dates,delta,0,where=delta>0,color='#009E73',alpha=.3)
    axes[1].fill_between(dates,delta,0,where=delta<0,color='#D55E00',alpha=.3)
    axes[1].axhline(0,color='.5',lw=.6);axes[1].set_ylabel('Correlation difference\noracle − frozen')
    for name,colour in [('frozen_background','.65'),('frozen_total','#0072B2'),('oracle_background','.3'),('oracle_total','#D55E00')]:
        area=np.array([r.get('valid_fraction_per_model',{}).get(name,np.nan) for r in records])*100
        axes[2].plot(dates,area,color=colour,lw=.55,alpha=.7)
    axes[2].plot(dates,common*100,color='black',lw=1,label='Common scoring area');axes[2].legend(frameon=False,fontsize=7,loc='lower right')
    axes[2].set_ylabel('Valid forecast\narea (%)');axes[2].set_ylim(0,100)
    for ax in axes:ax.grid(alpha=.2)
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=list(range(0,24,3)),tz=timezone.utc))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b\n%H:%M',tz=timezone.utc))
    axes[-1].set_xlabel('Valid time (UTC); forecasts issued 60 minutes earlier')
    fig.suptitle('10 February — oracle background evolution; fixed residual',fontsize=11)
    fig.tight_layout();save(fig,'correlation_timeseries')
    fig,axes=plt.subplots(1,2,figsize=(8.5,3.8))
    axes[0].scatter(values['frozen_total'],values['oracle_total'],s=7,color='#0072B2',alpha=.45)
    lo=min(np.nanmin(values['frozen_total']),np.nanmin(values['oracle_total']))-.03
    hi=max(np.nanmax(values['frozen_total']),np.nanmax(values['oracle_total']))+.03
    axes[0].plot([lo,hi],[lo,hi],color='.5',ls='--',lw=.8);axes[0].set_xlim(lo,hi);axes[0].set_ylim(lo,hi)
    axes[0].set(xlabel='Frozen-total correlation',ylabel='Oracle-background + fixed-residual correlation')
    axes[1].hist(delta[np.isfinite(delta)],bins=45,color='.6',edgecolor='white')
    axes[1].axvline(0,color='black',lw=.8);axes[1].axvline(summary['paired_delta']['mean'],color='#D55E00',label='Mean difference')
    axes[1].set(xlabel='Correlation difference: oracle − frozen',ylabel='Issue count');axes[1].legend(frameon=False,fontsize=8)
    fig.suptitle(f'{len(scored)} paired issue times; retrospective oracle; overlapping 60-minute targets',fontsize=10)
    fig.tight_layout();save(fig,'paired_comparison')
    blocks={}
    for r in scored:
        t=r['issue_time'];key=t.replace(hour=(t.hour//6)*6,minute=0,second=0,microsecond=0)
        blocks.setdefault(key,[]).append(r)
    block_rows=[]
    for t,rs in sorted(blocks.items()):
        d=[r['delta_correlation_oracle_minus_frozen'] for r in rs]
        block_rows.append(dict(block_start_utc=t.replace(tzinfo=timezone.utc).isoformat(),n=len(rs),
            mean_delta=float(np.mean(d)),median_delta=float(np.median(d)),positive_fraction=float(np.mean(np.array(d)>0))))
    summary['six_hour_blocks']=block_rows
    with (OUTPUT/'six_hour_blocks.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(block_rows[0]));writer.writeheader();writer.writerows(block_rows)
    source_manifest=json.loads((SOURCE/'manifest.json').read_text())
    slots=bson.BSON((SOURCE/'inputs.bson').read_bytes()).decode()['slots']
    db=get_db(target_db='BOM');load=FieldCache(db,source_manifest['product']);d=source_manifest['domain'];projection=make_map_projection(d)
    xx=d['start_x']+np.arange(250)*d['p_size'];yy=d['start_y']+np.arange(250)*d['p_size']
    for i in CONFIG['illustration_issue_indices']:
        r=records[i]
        with np.load(ARCHIVE/'cases'/f'{i:04d}.npz') as a:forecast=a['forecasts'];mask=a['common_mask']
        observed,_=load(slots[i+12]['current'])
        fig,axes=plt.subplots(1,5,figsize=(18,4.4),subplot_kw=dict(projection=projection))
        fields=[*forecast,observed]
        labels=[f'Frozen background only\nr={r["scores"]["frozen_background"]["correlation"]:.3f}',
                f'Frozen total\nr={r["scores"]["frozen_total"]["correlation"]:.3f}',
                f'Analysed background only\nr={r["scores"]["oracle_background"]["correlation"]:.3f}',
                f'Analysed background + residual\nr={r["scores"]["oracle_total"]["correlation"]:.3f}',
                'Observed at +60 min']
        for ax,z,label in zip(axes,fields,labels):
            ax.set_extent(projection.bounds,crs=projection);ax.set_facecolor('.88')
            mesh=ax.pcolormesh(xx,yy,np.where(mask,z,np.nan),cmap=cmap,norm=norm,transform=projection,shading='auto')
            ax.add_feature(cfeature.COASTLINE.with_scale('10m'),linewidth=.6,edgecolor='.25')
            ax.set_title(label,fontsize=9)
            gl=ax.gridlines(draw_labels=True,alpha=.3,linewidth=.4);gl.top_labels=False;gl.right_labels=False
            gl.xlabel_style={'size':7};gl.ylabel_style={'size':7}
        fig.suptitle(f'Issue {r["issue_time"]:%d %b %Y %H:%M} UTC → {r["target_time"]:%H:%M} UTC; common area {r["common_fraction"]*100:.1f}%',fontsize=10)
        fig.subplots_adjust(left=.035,right=.91,bottom=.12,top=.82,wspace=.2)
        cax=fig.add_axes([.94,.22,.012,.5]);fig.colorbar(mesh,cax=cax,label='Rain rate (mm/h)')
        save(fig,f'nowcast_case_{i:04d}')
    summary['background_endpoint_shift_difference_km']=describe([r['background_endpoint_shift_difference_km'] for r in scored])
    summary['oracle_background_only_minus_frozen_background_only']=describe(values['oracle_background']-values['frozen_background'])
    caption=('10 February: retrospective oracle-background +60-minute rain-rate benchmark. '
        'The initial residual remains fixed in Eulerian coordinates. Frozen controls retain the issue-time '
        'global vector. Oracle arms use stored original full-domain analysed vectors for each of the twelve '
        'future five-minute intervals, timestamped at their ending valid times. No background is recomputed '
        'from forecast footprints or valid scoring areas. These arms intentionally use future rainfall-derived '
        'motion, including the final verifying image, and are not operational forecasts or a strict skill upper bound. '
        'All arms use one-minute midpoint trajectories and one final initial-rain sample, without rain evolution '
        'or residual evolution/transport. Pearson correlations include dry pixels on the same valid intersection '
        'for all four arms per issue; the frozen controls are rescored on this mask, so their means need not match '
        'Experiment 2. Gray map regions are excluded from every score. Correlation is plotted at each verifying '
        'valid time, every five minutes; coverage curves show model-specific areas and their common intersection. '
        'No wraparound or dry inflow. Six-hour issue-time blocks are descriptive, not independent replicates.\n')
    (OUTPUT/'caption.txt').write_text(caption)
    summary['plot_source_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    summary['outputs']={p.name:sha256(p.read_bytes()).hexdigest() for p in OUTPUT.iterdir() if p.name!='summary.json'}
    (OUTPUT/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['outputs','six_hour_blocks']},indent=2))


if __name__=='__main__':main()
