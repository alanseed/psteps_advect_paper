"""Fixed-grid residual/total movies from the verified Experiment 1 grids.

No tracking, reconstruction, temporal smoothing, frame interpolation or DB writes.
"""
import argparse
from datetime import datetime,timezone
from hashlib import sha256
import fcntl
import inspect
import json
import logging
from pathlib import Path
import shutil
import subprocess
import time

import bson
from bson import json_util
import contourpy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.ticker import FuncFormatter
import matplotlib.patheffects as effects
import numpy as np
from PIL import Image
from cartopy.io import shapereader
from pyproj import CRS,Transformer
from shapely.geometry import box
from shapely.ops import transform
from pysteps_param import get_db
from pysteps_param.cli.rain_view import make_map_projection
from pysteps_param_bom_cases.event_lk import FieldCache,atomic_json
from run_hierarchical_tracking import ARCHIVE,RUN,POINTS

logging.getLogger('fontTools').setLevel(logging.WARNING)
ROOT=Path(__file__).resolve().parents[1]
OUTPUT=ROOT/'figs/experiment1_animations'
WORK=ARCHIVE/'animations_fixed_grid_v1'
CONFIG=dict(width=1920,height=1080,dpi=120,fps=10,frames=810,
    residual_speed_range_m_s=[0,15],total_speed_range_m_s=[0,40],
    arrow_stride_pixels=10,arrow_first_pixel=5,arrow_length_seconds=900,
    rain_contour_mm_h=1,coordinate_frame='fixed_Eulerian_native_Albers',
    temporal_smoothing=False,frame_interpolation=False,extra_spatial_smoothing=False,
    colour_map='viridis',encoder='libx264',crf=18,preset='fast')


def checksum(path):return sha256(Path(path).read_bytes()).hexdigest()


def coastlines(domain):
    path=Path(shapereader.natural_earth(resolution='10m',category='physical',name='coastline'))
    projector=Transformer.from_crs(4326,CRS.from_wkt(domain['projection']['epsg']),always_xy=True)
    pixel=domain['p_size'];x=domain['start_x'];y=domain['start_y']
    view=box(x-pixel/2,y-pixel/2,x+(domain['n_cols']-.5)*pixel,y+(domain['n_rows']-.5)*pixel)
    segments=[]
    for geometry in shapereader.Reader(path).geometries():
        if not geometry.intersects(box(148,-36,154,-31)):continue
        local=transform(projector.transform,geometry).intersection(view)
        if local.is_empty:continue
        for line in getattr(local,'geoms',[local]):
            if line.geom_type in ['LineString','LinearRing']:segments.append(np.array(line.coords))
    return segments,path


def freeze(source_manifest,records):
    verification=json.loads((ARCHIVE/'verification.json').read_text())
    assert verification['status']=='passed' and verification['slots']==810
    assert len(records)==810 and [r['index'] for r in records]==list(range(810))
    code={str(Path(__file__)):checksum(__file__),
          str(Path(inspect.getfile(make_map_projection))):checksum(inspect.getfile(make_map_projection)),
          str(Path(inspect.getfile(FieldCache))):checksum(inspect.getfile(FieldCache))}
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),run_id=RUN,settings=CONFIG,
        source_manifest_sha256=checksum(ARCHIVE/'manifest.json'),
        source_verification_sha256=checksum(ARCHIVE/'verification.json'),
        source_inputs_sha256=checksum(ARCHIVE/'inputs.bson'),
        source_configuration_sha256=source_manifest['configuration_sha256'],source_sha256=code,
        checkpoint_sha256={f'{r["index"]:04d}':checksum(ARCHIVE/'pairs'/f'{r["index"]:04d}.json') for r in records},
        matplotlib_version=matplotlib.__version__,numpy_version=np.__version__,
        ffmpeg_version=subprocess.check_output(['ffmpeg','-version'],text=True).splitlines()[0])
    path=WORK/'manifest.json'
    if path.exists():
        old=json.loads(path.read_text())
        for key in manifest:
            if key!='created_utc' and old[key]!=manifest[key]:raise ValueError('Frozen animation identity changed: '+key)
        return old
    (WORK/'frames').mkdir(parents=True,exist_ok=True)
    (WORK/'frame_checks').mkdir()
    (WORK/'source').mkdir()
    for i,name in enumerate(code):shutil.copy2(name,WORK/'source'/f'{i:02d}_{Path(name).name}')
    atomic_json(path,manifest)
    return manifest


class Renderer:
    def __init__(self,domain,segments):
        self.domain=domain;self.pixel=domain['p_size']
        self.shape=(domain['n_rows'],domain['n_cols'])
        projection=make_map_projection(domain)
        plt.rcParams.update({'font.size':10,'pdf.fonttype':42})
        self.fig=plt.figure(figsize=(16,9),dpi=CONFIG['dpi'])
        self.panels=[]
        yy,xx=np.indices(self.shape)
        k=CONFIG['arrow_first_pixel'];stride=CONFIG['arrow_stride_pixels']
        self.sample=(slice(k,None,stride),slice(k,None,stride))
        axx=domain['start_x']+xx[self.sample]*self.pixel
        ayy=domain['start_y']+yy[self.sample]*self.pixel
        for j,(kind,title,vmax,key_speed) in enumerate([
            ('residual','Relative rainfall-pattern motion',15,5),
            ('total','Total rainfall-pattern motion',40,20)]):
            offset=.5*j
            ax=self.fig.add_axes([.055+offset,.195,.395,.7],projection=projection)
            ax.set_xlim(projection.bounds[:2]);ax.set_ylim(projection.bounds[2:])
            im=ax.imshow(np.full(self.shape,np.nan),origin='lower',extent=projection.bounds,
                interpolation='nearest',cmap=CONFIG['colour_map'],norm=Normalize(0,vmax),zorder=0)
            ax.add_collection(LineCollection(segments,colors='white',linewidths=1.65,zorder=3))
            ax.add_collection(LineCollection(segments,colors='.12',linewidths=.65,zorder=4))
            rain=LineCollection([],colors='white',linewidths=.5,alpha=.55,zorder=5)
            ax.add_collection(rain)
            q=ax.quiver(axx,ayy,np.zeros_like(axx),np.zeros_like(ayy),
                angles='xy',scale_units='xy',scale=1/CONFIG['arrow_length_seconds'],
                color='white',edgecolors='.1',linewidths=.25,width=.0024,zorder=6)
            ax.quiverkey(q,.04,-.12,key_speed,f'{key_speed} m/s',labelpos='E',coordinates='axes')
            dots=ax.scatter([],[],s=3,color='#f000d0',alpha=.8,zorder=7)
            for name,(row,col) in POINTS.items():
                x=domain['start_x']+col*self.pixel;y=domain['start_y']+row*self.pixel
                ax.plot(x,y,'+',color='red',ms=10,mew=2,zorder=9,
                    path_effects=[effects.Stroke(linewidth=3.5,foreground='white'),effects.Normal()])
                ax.text(x+3500,y+3500,name,fontsize=10,color='red',zorder=10,
                    bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=1))
            ticks=np.arange(-100000,100001,50000)
            ax.set_xticks(ticks);ax.set_yticks(ticks)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1000:g}'))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x/1000:g}'))
            ax.set_xlabel('Projected x (km)');ax.set_ylabel('Projected y (km)')
            ax.grid(alpha=.15,lw=.5)
            self.fig.text(.25+offset,.975,title,ha='center',fontsize=15)
            clock=self.fig.text(.25+offset,.945,'',ha='center',fontsize=11)
            background=self.fig.text(.25+offset,.918,'',ha='center',fontsize=9)
            info=ax.text(.015,.982,'',transform=ax.transAxes,va='top',fontsize=8,zorder=12,
                bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=3))
            unavailable=ax.text(.5,.5,'',transform=ax.transAxes,ha='center',va='center',
                fontsize=14,color='.25',zorder=13,bbox=dict(facecolor='white',alpha=.95,edgecolor='.7'))
            cax=self.fig.add_axes([.15+offset,.095,.30,.017])
            cb=self.fig.colorbar(im,cax=cax,orientation='horizontal',extend='max')
            cb.set_label(('Relative' if kind=='residual' else 'Total')+' speed (m/s)',fontsize=9)
            cb.ax.tick_params(labelsize=8)
            self.fig.text(.25+offset,.026,'White arrows: 10 km display grid  |  Magenta dots: accepted LK origins',ha='center',fontsize=7.5)
            self.fig.text(.25+offset,.009,'White outlines: rain > 1 mm/h  |  Native 5-minute samples; 10 fps; no smoothing',ha='center',fontsize=7.5)
            self.panels.append(dict(ax=ax,image=im,arrows=q,dots=dots,rain=rain,clock=clock,
                background=background,info=info,unavailable=unavailable,kind=kind,vmax=vmax))

    def render(self,record,dense,sparse,rain,path):
        d=self.domain;xx=d['start_x']+np.arange(d['n_cols'])*self.pixel
        yy=d['start_y']+np.arange(d['n_rows'])*self.pixel
        contours=contourpy.contour_generator(x=xx,y=yy,z=np.ma.masked_invalid(rain)).lines(CONFIG['rain_contour_mm_h'])
        g=record['global_motion'];a=sparse.get('hier_accepted_mask',np.zeros(0,bool))
        xy=sparse.get('hier_xy',np.empty((0,2)))[a]
        xy_m=xy*self.pixel+[d['start_x'],d['start_y']]
        frame_stats={}
        stamp=record['valid_time'].strftime('%d %b %Y %H:%M UTC')
        for panel in self.panels:
            kind=panel['kind'];values=dense.get('hier_'+kind+'_forward_equivalent_m_s')
            panel['clock'].set_text(f'{stamp}  |  slot {record["index"]+1}/810')
            panel['background'].set_text(f'Background U={g["u"]:.2f}, V={g["v"]:.2f} m/s  |  fixed Eulerian frame' if g['credible'] else 'Background unavailable  |  fixed Eulerian frame')
            panel['rain'].set_segments(contours)
            panel['dots'].set_offsets(xy_m)
            if values is None:
                panel['image'].set_data(np.full(self.shape,np.nan))
                panel['arrows'].set_UVC(np.full((25,25),np.nan),np.full((25,25),np.nan))
                panel['unavailable'].set_text('Motion unavailable\nMissing preceding rain field')
                panel['unavailable'].set_visible(True);panel['info'].set_text('No synthetic zero motion')
                frame_stats[kind]=dict(status='unavailable')
            else:
                speed=np.hypot(values[0],values[1]);clipped=float(np.mean(speed>panel['vmax'])*100)
                panel['image'].set_data(speed)
                panel['arrows'].set_UVC(values[0][self.sample],values[1][self.sample])
                panel['unavailable'].set_visible(False)
                panel['info'].set_text(f'{len(xy)} supported LK vectors\nMax speed {speed.max():.1f} m/s; above colour scale: {clipped:.2f}%')
                frame_stats[kind]=dict(status='data',maximum_speed_m_s=float(speed.max()),
                    above_colour_scale_percent=clipped,mean_speed_m_s=float(speed.mean()))
        self.fig.canvas.draw()
        image=Image.fromarray(np.asarray(self.fig.canvas.buffer_rgba())).convert('RGB')
        temporary=path.with_suffix('.tmp')
        image.save(temporary,format='PNG',compress_level=1);temporary.replace(path)
        return frame_stats


def encode():
    OUTPUT.mkdir(parents=True,exist_ok=True)
    outputs=[OUTPUT/'comparison.mp4',OUTPUT/'relative_motion.mp4',OUTPUT/'total_motion.mp4']
    command=['ffmpeg','-hide_banner','-y','-framerate',str(CONFIG['fps']),'-start_number','0',
        '-i',str(WORK/'frames/%04d.png'),'-filter_complex',
        '[0:v]split=3[combined][left][right];[left]crop=iw/2:ih:0:0[relative];[right]crop=iw/2:ih:iw/2:0[total]']
    for label,path in zip(['combined','relative','total'],outputs):
        command+=['-map',f'[{label}]','-an','-c:v','libx264','-preset',CONFIG['preset'],
            '-crf',str(CONFIG['crf']),'-pix_fmt','yuv420p','-threads','2','-movflags','+faststart',str(path)]
    with (WORK/'ffmpeg.log').open('w') as stream:
        subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,check=True)
    verified={}
    for path in outputs:
        result=json.loads(subprocess.check_output(['ffprobe','-v','error','-count_frames','-select_streams','v:0',
            '-show_entries','stream=codec_name,width,height,r_frame_rate,nb_read_frames,duration,pix_fmt',
            '-of','json',str(path)],text=True))['streams'][0]
        assert int(result['nb_read_frames'])==810 and result['r_frame_rate']=='10/1'
        assert abs(float(result['duration'])-81)<.001
        assert result['height']==1080 and result['width']==(1920 if path.name=='comparison.mp4' else 960)
        assert result['codec_name']=='h264' and result['pix_fmt']=='yuv420p'
        verified[path.name]=dict(**result,sha256=checksum(path),bytes=path.stat().st_size)
    return verified


def finish(manifest,records,verified):
    for name,box_ in [('comparison',None),('relative_motion',(0,0,960,1080)),('total_motion',(960,0,1920,1080))]:
        image=Image.open(WORK/'frames/0385.png')
        if box_:image=image.crop(box_)
        image.save(OUTPUT/(name+'_preview.png'))
    shutil.copy2(WORK/'frames/0000.png',OUTPUT/'initial_missing_frame.png')
    caption=('Experiment 1 fixed-Eulerian animations, 30 June 2025 03:55 through 2 July 2025 23:20 UTC. '
        '810 native five-minute slots at 10 fps (81 seconds), including one explicitly unavailable initial motion field. '
        'The relative movie shows the saved OK reconstruction of accepted residual backward-LK observations; '
        'the total movie adds the stored global background. Arrows are forward-equivalent rainfall-pattern velocities, '
        'sampled on a fixed 10 km display lattice from the original 1 km grids. Their length corresponds to velocity '
        'times 900 seconds, identically in both panels. Colour limits are fixed at 0–15 m/s for relative and 0–40 m/s '
        'for total speed; colourbar extensions and each-frame overflow percentages identify values beyond these ranges. '
        'All arrow magnitudes are retained, without saturation or normalisation. White outlines mark current rain >1 mm/h; '
        'magenta dots show accepted supported sparse LK origins. These are support indicators, not confidence bounds. '
        'No rain mask hides the extrapolated field. Coastline is Natural Earth 1:10m, projected with the rain-view '
        'Terry Hills Albers map helper. No extra spatial smoothing, temporal smoothing, intermediate frames or particle '
        'trajectories. Missing motion is not zero. These are reconstructed apparent-motion fields, not independently '
        'observed atmospheric winds or a validated severe-weather product.\n')
    (OUTPUT/'caption.txt').write_text(caption)
    (OUTPUT/'watch.html').write_text('''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>July motion-field animations</title><style>body{font:16px system-ui;max-width:1500px;margin:24px auto;padding:0 20px;background:#f5f6f8;color:#182232}video{width:100%;max-height:82vh;background:white}button,select{font:inherit;padding:7px;margin:4px}p{line-height:1.5}</style><h1>July rainfall-pattern motion</h1><p>30 June–2 July 2025 UTC. Native five-minute fields; 810 frames in 81 seconds. White contours: rain &gt;1 mm/h. Magenta dots: accepted LK origins.</p><label>View <select id="view"><option value="comparison">Relative and total</option><option value="relative_motion">Relative motion</option><option value="total_motion">Total motion</option></select></label><label>Speed <select id="rate"><option value="0.5">0.5×</option><option value="1" selected>1×</option><option value="2">2×</option></select></label><button id="back">Previous frame</button><button id="next">Next frame</button><video id="movie" controls loop preload="metadata" poster="comparison_preview.png"><source src="comparison.mp4" type="video/mp4"></video><p>Arrow and colour scales remain fixed. Relative speed uses 0–15 m/s; total uses 0–40 m/s. Frames report values above the colour range. These are reconstructed rainfall-pattern velocities; no temporal smoothing or interpolated frames.</p><script>const movie=document.getElementById('movie'),view=document.getElementById('view'),rate=document.getElementById('rate');view.onchange=()=>{let t=movie.currentTime;movie.src=view.value+'.mp4';movie.poster=view.value+'_preview.png';movie.onloadedmetadata=()=>{movie.currentTime=t;movie.playbackRate=+rate.value}};rate.onchange=()=>movie.playbackRate=+rate.value;document.getElementById('back').onclick=()=>{movie.pause();movie.currentTime=Math.max(0,movie.currentTime-.1)};document.getElementById('next').onclick=()=>{movie.pause();movie.currentTime=Math.min(movie.duration-.001,movie.currentTime+.1)};</script></html>''')
    checks=[json.loads(p.read_text()) for p in sorted((WORK/'frame_checks').glob('*.json'))]
    assert len(checks)==810 and sum(c['status']=='data' for c in checks)==809
    summary=dict(status='complete',created_utc=datetime.now(timezone.utc).isoformat(),source_run_id=RUN,
        source_configuration_sha256=manifest['source_configuration_sha256'],archive=str(WORK),settings=CONFIG,
        videos=verified,frames=810,data_frames=809,unavailable_frames=[0],
        first_utc=records[0]['valid_time'].replace(tzinfo=timezone.utc).isoformat(),
        last_utc=records[-1]['valid_time'].replace(tzinfo=timezone.utc).isoformat(),
        maximum_residual_speed_m_s=max(c['speed_stats']['residual'].get('maximum_speed_m_s',0) for c in checks),
        maximum_total_speed_m_s=max(c['speed_stats']['total'].get('maximum_speed_m_s',0) for c in checks),
        frames_above_residual_colour_scale=sum(c['speed_stats']['residual'].get('above_colour_scale_percent',0)>0 for c in checks),
        frames_above_total_colour_scale=sum(c['speed_stats']['total'].get('above_colour_scale_percent',0)>0 for c in checks),
        database_writes=False,source_estimator_changed=False,
        outputs={p.name:checksum(p) for p in OUTPUT.iterdir() if p.name!='summary.json'})
    atomic_json(OUTPUT/'summary.json',summary)
    atomic_json(WORK/'verification.json',summary)
    archive_copy=WORK/'review_outputs'
    if not archive_copy.exists():shutil.copytree(OUTPUT,archive_copy)
    record=ROOT/'docs/motion_evolution_experiment.md'
    marker='### Animation outputs — animations_fixed_grid_v1'
    if marker not in record.read_text():
        with record.open('a') as f:
            f.write('\n\n## Experiment 1 animation results — '+datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')+'\n\n'+marker+'\n\n')
            f.write('Created fixed-grid residual, total and side-by-side H.264 MP4s from the existing verified grids. No LK, kriging, scientific settings or database products were changed. Source animation manifest, source snapshots, all rendered PNG frames, per-frame source/frame checksums, encoder log and verification are preserved at `'+str(WORK)+'`.\n\n')
            f.write('Outputs are under `figs/experiment1_animations/`: `relative_motion.mp4`, `total_motion.mp4`, `comparison.mp4`, and `watch.html` with playback-rate and frame-step controls. All movies contain 810 five-minute slots, at 10 fps, lasting 81 s. The initial slot explicitly displays missing predecessor/no motion. Residual and total crops are 960 by 1080; the comparison is 1920 by 1080. Codec, pixel format, decoded frame counts, rates, dimensions and duration were independently inspected with ffprobe.\n\n')
            f.write('Display: fixed 10 km arrow lattice sampled from the 1 km grids; identical arrow scale equivalent to 900 seconds in both panels; fixed relative-speed range 0–15 m/s and total range 0–40 m/s. Overflow is shown through colourbar extensions and per-frame percentages, without truncating arrow magnitudes. Current rain >1 contours, accepted LK origins, coastline, A/B points, UTC time, background U/V, supported-vector count and maximum speed provide context. Maximum speeds across frames are '+f'{summary["maximum_residual_speed_m_s"]:.2f} m/s (residual) and {summary["maximum_total_speed_m_s"]:.2f} m/s (total). '+f'{summary["frames_above_residual_colour_scale"]} residual frames and {summary["frames_above_total_colour_scale"]} total frames contain some values beyond their colour scale. No extra spatial/temporal smoothing, frame interpolation, rain masking of the reconstructed field or particle integration.\n\n')
            f.write('These movies support subjective inspection of pattern translation, deformation and changing tracking support. They are not a new motion estimator, a test of residual stationarity or independent evidence of atmospheric convergence/rotation or severe-weather skill. Visual observations will be recorded separately after review.\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='outputs'},indent=2),flush=True)


def main(indices=None):
    WORK.mkdir(parents=True,exist_ok=True)
    with (WORK/'animation.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        source_manifest=json.loads((ARCHIVE/'manifest.json').read_text())
        records=[json_util.loads(p.read_text()) for p in sorted((ARCHIVE/'pairs').glob('*.json'))]
        slots=bson.BSON((ARCHIVE/'inputs.bson').read_bytes()).decode()['slots']
        manifest=freeze(source_manifest,records)
        domain=source_manifest['domain'];segments,coast_path=coastlines(domain)
        atomic_json(WORK/'coastline.json',dict(source=str(coast_path),shp_sha256=checksum(coast_path)))
        renderer=Renderer(domain,segments)
        db=get_db(target_db='BOM');load=FieldCache(db,source_manifest['product'])
        for i in (indices if indices is not None else range(810)):
            record=records[i];path=WORK/'frames'/f'{i:04d}.png';check_path=WORK/'frame_checks'/f'{i:04d}.json'
            arrays={};source_checks={}
            for kind in ['dense','sparse']:
                ref=record['payloads'].get(kind)
                if not ref:continue
                source_path=ARCHIVE/'pairs'/f'{i:04d}_{kind}.npz'
                h=checksum(source_path);assert h==ref['sha256']
                source_checks[kind]=h
                with np.load(source_path,allow_pickle=False) as a:
                    if kind=='dense':arrays[kind]={name:a[name] for name in ['hier_residual_forward_equivalent_m_s','hier_total_forward_equivalent_m_s']}
                    else:arrays[kind]={name:a[name] for name in ['hier_xy','hier_accepted_mask']}
            if path.exists() and check_path.exists():
                check=json.loads(check_path.read_text())
                assert check['source_payload_sha256']==source_checks and check['png_sha256']==checksum(path)
                continue
            started=time.monotonic();rain,_=load(slots[i]['current'])
            stats=renderer.render(record,arrays.get('dense',{}),arrays.get('sparse',{}),rain,path)
            atomic_json(check_path,dict(index=i,valid_time_utc=record['valid_time'].replace(tzinfo=timezone.utc).isoformat(),
                status=record['status'],source_payload_sha256=source_checks,png_sha256=checksum(path),speed_stats=stats))
            if i%25==0 or indices is not None:print(f'Frame {i:04d}/809 {record["status"]} {time.monotonic()-started:.2f}s',flush=True)
        plt.close(renderer.fig)
        if indices is None:
            print('Encoding verified frame sequence',flush=True)
            verified=encode();finish(manifest,records,verified)
        else:print('Preview frames only; no movie encoded',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--indices')
    args=parser.parse_args();main([int(v) for v in args.indices.split(',')] if args.indices else None)
