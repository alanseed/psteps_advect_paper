"""Rainfall-only review of a prelisted convective contrast, before forecast scoring."""
from datetime import datetime,timedelta,timezone
from hashlib import sha256
import csv,json
from pathlib import Path
import shutil

import bson
from bson import ObjectId
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import cartopy.feature as cfeature
import logging
logging.getLogger('fontTools').setLevel(logging.WARNING)
from pysteps_param import get_db,get_rainfield_np,make_nc_name
from pysteps_param.cli.rain_view import make_map_projection
from pysteps_param.rain_style import cmap,norm

ROOT=Path(__file__).resolve().parents[1]
STORM='6b02748b146d6af5e47fae1c'
TIMES=[datetime(2025,2,9,18),datetime(2025,2,10,0),datetime(2025,2,10,2),
       datetime(2025,2,10,4),datetime(2025,2,10,6),datetime(2025,2,10,7)]


def main():
    now=datetime.now(timezone.utc);stamp=now.strftime('%Y%m%dT%H%M%SZ')
    archive=Path.home()/'data/alan/psteps_advect_data/runs/motion_evolution'/('convective_case_review_'+stamp)
    archive.mkdir(parents=True,exist_ok=False)
    output=ROOT/'figs/convective_case_review';output.mkdir(exist_ok=True)
    db=get_db(target_db='BOM');event=db.storms.find_one({'_id':ObjectId(STORM)})
    domain=db.config.find_one({'kind':'domain','name':'syd_1km'})
    records=list(db.client.BOM_advection.advection_characterisation.find({'run_id':'syd_2025_characterisation_v1','storm_id':STORM}).sort('valid_time',1))
    dates=[event['start']+i*timedelta(minutes=5) for i in range(int((event['end']-event['start']).total_seconds()/300)+1)]
    assert len(records)==len(dates)==209
    frames={};rows=[];inventory=[]
    for i,t in enumerate(dates):
        name=make_nc_name('syd_1km','qpe',t,None,None)
        source=db.field_catalogue.find_one({'filename':name})
        inventory.append(source)
        row=dict(valid_time_utc=t.replace(tzinfo=timezone.utc).isoformat(),status=source['status'] if source else 'uncatalogued',
            valid_fraction=None,domain_mean_mm_h=None,fraction_gt_1=None,fraction_gt_10=None,fraction_gt_30=None,
            decoded_max_mm_h=None,global_credible=records[i]['global_motion']['credible'])
        if source and source['status'] in ['data','zero']:
            rain,metadata=get_rainfield_np(db,name,missing_as_nan=True)
            assert rain.shape==(250,250) and metadata['units']=='mm/h'
            finite=np.isfinite(rain)
            row.update(valid_fraction=float(finite.mean()),domain_mean_mm_h=float(np.nanmean(rain)),
                fraction_gt_1=float(np.mean(rain[finite]>1)),fraction_gt_10=float(np.mean(rain[finite]>10)),
                fraction_gt_30=float(np.mean(rain[finite]>30)),decoded_max_mm_h=float(np.nanmax(rain)))
            if t in TIMES:frames[t]=rain
        rows.append(row)
    projection=make_map_projection(domain)
    xx=domain['start_x']+np.arange(250)*1000;yy=domain['start_y']+np.arange(250)*1000
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
    fig,axes=plt.subplots(2,3,figsize=(11.5,8.4),subplot_kw=dict(projection=projection))
    for ax,t in zip(axes.ravel(),TIMES):
        rain=frames[t];ax.set_extent(projection.bounds,crs=projection)
        mesh=ax.pcolormesh(xx,yy,rain,cmap=cmap,norm=norm,transform=projection,shading='auto')
        ax.add_feature(cfeature.COASTLINE.with_scale('10m'),edgecolor='.2',linewidth=.7)
        ax.set_title(t.strftime('%d %b %Y %H:%M UTC'),fontsize=9)
        gl=ax.gridlines(draw_labels=True,linewidth=.4,alpha=.3);gl.top_labels=False;gl.right_labels=False
        gl.xlabel_style={'size':7};gl.ylabel_style={'size':7}
    fig.subplots_adjust(left=.05,right=.9,top=.9,bottom=.06,hspace=.25,wspace=.2)
    cax=fig.add_axes([.93,.2,.015,.6]);fig.colorbar(mesh,cax=cax,label='Rain rate (mm/h)')
    fig.suptitle('10 February Sydney thunderstorm candidate — rainfall-only case review',fontsize=12)
    for ext in ['png','pdf']:fig.savefig(output/('february10_rain_overview.'+ext),dpi=220)
    plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(9,4.8),sharex=True)
    for threshold,colour in [(1,'#0072B2'),(10,'#D55E00'),(30,'#009E73')]:
        values=[r[f'fraction_gt_{threshold}']*100 if r[f'fraction_gt_{threshold}'] is not None else np.nan for r in rows]
        axes[0].plot(dates,values,label=f'> {threshold} mm/h',color=colour,lw=.9)
    axes[0].legend(frameon=False,ncol=3);axes[0].set_ylabel('Fraction of observed\ndomain (%)')
    axes[1].plot(dates,[r['domain_mean_mm_h'] for r in rows],color='black',lw=.9)
    axes[1].set_ylabel('Domain-mean rain\n(mm/h)')
    for ax in axes:
        ax.grid(alpha=.2)
        for t in TIMES:ax.axvline(t,color='.7',lw=.5,ls=':')
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(interval=3,tz=timezone.utc))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b\n%H:%M',tz=timezone.utc))
    axes[-1].set_xlabel('Valid time (UTC); dotted lines mark the overview frames')
    fig.suptitle('Catalogue event: 9 February 14:05–10 February 07:25 UTC',fontsize=11)
    fig.tight_layout()
    for ext in ['png','pdf']:fig.savefig(output/('february10_activity.'+ext),dpi=220)
    plt.close(fig)
    with (output/'february10_rainfall_timeseries.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    credible=[r['global_motion']['credible'] for r in records]
    eligibility={label:[i for i in range(len(dates)-12) if credible[i] and records[i]['source_outcome']=='vectors' and
        (not oracle or all(credible[i+1:i+13]))] for label,oracle in [('initial_background_only',False),('all_future_backgrounds',True)]}
    summary=dict(created_utc=now.isoformat(),storm_id=STORM,catalogue_start_utc=rows[0]['valid_time_utc'],
        catalogue_end_utc=rows[-1]['valid_time_utc'],rain_slots=len(rows),fully_observed_slots=sum(r['valid_fraction']==1 for r in rows),
        credible_global_pairs=sum(credible),noncredible_global_times=[r['valid_time'].replace(tzinfo=timezone.utc).isoformat() for r in records if not r['global_motion']['credible']],
        archived_dense_available=db.oflow_catalogue.count_documents({'metadata.archive.storm_id':STORM,'status':'data'}),
        planned_plus60_issues=len(dates)-12,initially_eligible_issues={k:len(v) for k,v in eligibility.items()},
        eligibility_note='Based on old E1 global/sparse availability; new backward residual extraction still required',
        overview_times_utc=[t.replace(tzinfo=timezone.utc).isoformat() for t in TIMES],
        selection_basis='Previously agreed significant-event shortlist and documented thunderstorms/flash flooding; no forecast scores inspected',
        sources=[{'url':'https://www.bom.gov.au/clim_data/IDCKGC1AR0/202502.summary.shtml',
                  'evidence':'Bureau reports 10 February Greater Sydney thunderstorm rainfall and flash flooding'},
                 {'url':'https://www.ses.nsw.gov.au/news/flash-flooding-sydney-thunderstorm-sweeps-city',
                  'evidence':'SES reports more than 20 metropolitan flood rescues on Monday 10 February'}],
        forecast_experiments_run=False,database_writes=False,archive=str(archive),script_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    caption=('Rainfall-only review of the previously shortlisted 10 February 2025 Sydney thunderstorm case. '
        'The frozen catalogue window is 9 February 14:05 to 10 February 07:25 UTC. Six fixed overview times '
        'were selected before inspecting forecast skill. Rain-view projection and rain-rate colour style, with '
        'Natural Earth coastline. Activity curves show observed-domain area strictly above 1, 10 and 30 mm/h '
        'and domain-mean rain rate. Missing is not dry. The complete event need not be uniformly convective. '
        'Selection is supported by Bureau/SES reports, not peak decoded intensity alone; many archived fields '
        'share a decoded maximum of 99.4 mm/h, whose ceiling should not be interpreted as a storm ranking. '
        'This is a case review, not a completed forecast experiment or untouched independent validation.\n')
    (output/'caption.txt').write_text(caption)
    summary['outputs']={p.name:sha256(p.read_bytes()).hexdigest() for p in output.iterdir() if p.name!='summary.json'}
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (archive/'inventory.bson').write_bytes(bson.BSON.encode(dict(event=event,domain=domain,rain=inventory,characterisation=records)))
    shutil.copy2(__file__,archive/'review_source.py');shutil.copytree(output,archive/'figures')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
