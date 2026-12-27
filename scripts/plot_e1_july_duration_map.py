"""Redraw the frozen July rain-duration map with projected Natural Earth coastline."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
import numpy as np
from cartopy.io import shapereader
from pyproj import CRS, Transformer
from shapely.geometry import Point, box
from shapely.ops import transform, unary_union

ROOT = Path(__file__).resolve().parents[1]


def draw_duration_map(domain, counts, coverage, row, col, figdir, second_point=None, supplement=False):
    pixel = domain['p_size']
    shape = counts.shape
    x = domain['start_x'] + col*pixel
    y = domain['start_y'] + row*pixel
    extent = [(domain['start_x']-pixel/2)/1000,
              (domain['start_x']+(shape[1]-.5)*pixel)/1000,
              (domain['start_y']-pixel/2)/1000,
              (domain['start_y']+(shape[0]-.5)*pixel)/1000]
    coastpath = Path(shapereader.natural_earth(resolution='10m', category='physical', name='coastline'))
    projector = Transformer.from_crs(4326, CRS.from_wkt(domain['projection']['epsg']), always_xy=True)
    def project_km(lon, lat, z=None):
        east, north = projector.transform(lon, lat)
        return np.asarray(east)/1000, np.asarray(north)/1000
    view = box(extent[0], extent[2], extent[1], extent[3])
    local = []
    for coast in shapereader.Reader(coastpath).geometries():
        if not coast.intersects(box(148,-36,154,-31)):
            continue
        projected = transform(project_km, coast)
        if projected.intersects(view):
            local.append(projected.intersection(view))
    assert local, 'No coastline intersects map'
    fig, ax = plt.subplots(figsize=(6.8,5.6))
    image = ax.imshow(np.where(coverage>0,counts/12,np.nan),origin='lower',extent=extent,cmap='Greys' if supplement else 'viridis', interpolation='nearest')
    for geom in local:
        for line in getattr(geom,'geoms',[geom]):
            a = np.asarray(line.coords)
            ax.plot(a[:,0],a[:,1],color='black',lw=.8,zorder=3)
    ax.plot([],[],color='black',lw=.8,label='Coastline')
    halo = [effects.withStroke(linewidth=4, foreground='white')] if supplement else []
    ax.plot(x/1000,y/1000,'+',color='black' if supplement else 'red',path_effects=halo,ms=12,mew=2,label='A: offshore maximum' if second_point else 'Selected maximum duration',zorder=5)
    ax.annotate(f'A: {counts[row,col]/12:g} h' if second_point else f'{counts[row,col]/12:g} h maximum',xy=(x/1000,y/1000),xytext=(x/1000+20,y/1000-25),
                fontsize=8,color='black',bbox=dict(facecolor='white',alpha=.85,edgecolor='none'),
                arrowprops=dict(arrowstyle='-',color='black',lw=.7),zorder=6)
    if second_point is not None:
        second_row, second_col = second_point
        sx = (domain['start_x']+second_col*pixel)/1000
        sy = (domain['start_y']+second_row*pixel)/1000
        ax.plot(sx,sy,'x',color='black' if supplement else '#d000d0',path_effects=halo,ms=10,mew=2,label='B: SW hills' if supplement else 'B: southwestern maximum',zorder=5)
        ax.annotate(f'B: {counts[second_row,second_col]/12:g} h',xy=(sx,sy),xytext=(sx-43,sy+32),
                    fontsize=8,color='black',bbox=dict(facecolor='white',alpha=.85,edgecolor='none'),
                    arrowprops=dict(arrowstyle='-',color='black',lw=.7),zorder=6)
    ax.set(xlim=extent[:2],ylim=extent[2:],xlabel='Projected x (km)',ylabel='Projected y (km)',
           title='' if supplement else 'Event duration with rain > 1 mm h$^{-1}$')
    if supplement:
        ax.grid(color='.5', linestyle=':', linewidth=.55)
    ax.legend(loc='upper left',fontsize=8,framealpha=.9)
    ax.text(.99,.01,'Coastline: Natural Earth 1:10m',transform=ax.transAxes,ha='right',fontsize=6,
            bbox=dict(facecolor='white',alpha=.8,edgecolor='none'))
    fig.colorbar(image,ax=ax,label='Wet Duration (h)' if supplement else 'Wet duration (h; five minutes per occurrence)')
    fig.tight_layout()
    outputs=[]
    for ext in ['png','pdf']:
        stem = 'supp_fig1' if supplement else 'e1_july_eulerian_rain_duration'
        p=figdir/(stem+'.'+ext)
        fig.savefig(p,dpi=250);outputs.append(p)
    plt.close(fig)
    return outputs, dict(source='Natural Earth 1:10 million coastline',
        source_path=str(coastpath),source_shp_sha256=sha256(coastpath.read_bytes()).hexdigest(),
        projection='Transformed from EPSG:4326 to the BOM Terry Hills Albers CRS',
        selected_point_nearest_coastline_km=Point(x/1000,y/1000).distance(unary_union(local)))


def main():
    figdir=ROOT/'figs'
    summarypath=figdir/'e1_july_eulerian_summary.json'
    summary=json.loads(summarypath.read_text())
    source=Path(summary['archive'])
    inventory=json.loads((source/'inventory.json').read_text())
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    backup=source/('before_coastline_'+stamp)
    backup.mkdir()
    for p in [summarypath, figdir/'e1_july_eulerian_caption.txt',
              figdir/'e1_july_eulerian_rain_duration.png',figdir/'e1_july_eulerian_rain_duration.pdf']:
        shutil.copy2(p,backup/p.name)
    plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
    with np.load(source/'rain_occurrence.npz') as a:
        outputs,coast=draw_duration_map(inventory['domain'],a['wet_count'],a['valid_count'],
                                       int(a['selected_row']),int(a['selected_col']),figdir)
    caption=figdir/'e1_july_eulerian_caption.txt'
    caption.write_text(caption.read_text().rstrip()+
        '\nDuration-map coastline: Natural Earth 1:10 million, transformed from geographic coordinates '
        'to the native Terry Hills Albers analysis projection. The selected maximum lies offshore, '
        f'approximately {coast["selected_point_nearest_coastline_km"]:.1f} km from the mapped coastline. '
        'No terrain or elevation is shown.\n')
    outputs.append(caption)
    summary['coastline_revision']=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        backup=str(backup),**coast,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    for p in outputs:
        summary['outputs'][str(p.relative_to(ROOT))]=sha256(p.read_bytes()).hexdigest()
    summarypath.write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    (backup.parent/('coastline_revision_'+stamp+'.json')).write_text(json.dumps(summary['coastline_revision'],indent=2)+'\n')
    shutil.copy2(__file__,backup.parent/('coastline_source_'+stamp+'.py'))
    print(json.dumps(summary['coastline_revision'],indent=2))


if __name__=='__main__':
    main()
