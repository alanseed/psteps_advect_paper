#!/usr/bin/env python
"""Read-only, equal-storm selection of a dense Sydney synthetic environment."""
from collections import defaultdict
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import csv
import json
import argparse
import numpy as np
from scipy.spatial.distance import pdist
from pysteps_param import get_db
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.cases_io import ResearchStore, digest
from psteps_advect.lk_variograms import clean

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = Path.home()/'data/alan/psteps_advect_data/runs/paper/synthetic_lk/window_attribution_v1'

def select(out):
    ensure_writable(out)
    out.mkdir(parents=True, exist_ok=False)
    db = get_db(target_db='BOM_advection')
    run = db.runs.find_one({'_id':'syd_2025_fixed_lk_v1'})
    if run['status'] != 'complete': raise ValueError('Incomplete LK source')
    field_run=db.field_parameter_runs.find_one({'_id':'syd_2025_fields_v1'})
    if field_run is None or field_run['status']!='complete' or field_run['manifest']['source_lk_manifest_sha256']!=run['manifest_sha256']:
        raise ValueError('Field source is incomplete or does not match the LK source')
    fields = defaultdict(list); pairs = defaultdict(list)
    for f in db.field_parameters.find({'run_id':'syd_2025_fields_v1'}, {'spectrum':0,'source':0}):
        fields[f['storm_id']].append(f)
    projection = dict.fromkeys(['storm_id','valid_time','counts','outcome','payload_id','payload_sha256','accepted_summary'],1)
    for p in db.pairs.find({'run_id':run['_id']},projection).sort([('storm_id',1),('valid_time',1)]):
        pairs[p['storm_id']].append(p)
    rows=[]
    for sid in run['manifest']['storm_ids']:
        ps=pairs[sid]; good=[p for p in ps if p['outcome']=='vectors']; fs=fields[sid]
        rows.append(dict(storm_id=sid,start=str(ps[0]['valid_time']),end=str(ps[-1]['valid_time']),pairs=len(ps),
            complete_fraction=len(good)/len(ps), median_detected=float(np.median([p['counts']['detected'] for p in good])),
            p25_detected=float(np.quantile([p['counts']['detected'] for p in good],.25)),
            median_accepted=float(np.median([p['counts']['accepted'] for p in good])),
            cap_fraction=float(np.mean([p['counts']['detected']>=1000 for p in good])),
            median_war=float(np.median([f['rain_fraction'] for f in fs if f['status']=='data'])),
            median_tracking_fraction=float(np.median([p['counts']['tracked']/max(1,p['counts']['detected']) for p in good]))))
    if sum(len(v) for v in pairs.values()) != run['pairs'] or sum(len(v) for v in fields.values()) != field_run['fields']:
        raise ValueError('Source inventory changed')
    # Quantiles use one scalar per storm. Mid-ranks resolve ties symmetrically.
    for key in ['median_detected','median_war']:
        a=np.array([r[key] for r in rows])
        for r in rows:r[key+'_rank']=float((np.sum(a<r[key])+.5*np.sum(a==r[key]))/len(a))
    cut={k:float(np.quantile([r[k] for r in rows],2/3)) for k in ['median_detected','median_war']}
    store=ResearchStore(db)
    for row in rows:
        row['upper_both']=all(row[k]>=cut[k] for k in cut)
        row['eligible']=False
        if not row['upper_both']:continue
        ps=[p for p in pairs[row['storm_id']] if p['outcome']=='vectors']
        samples=[ps[i] for i in np.unique(np.linspace(0,len(ps)-1,9).round().astype(int))]
        geometry=[]
        for p in samples:
            raw=store.fs.get(p['payload_id']).read()
            if sha256(raw).hexdigest()!=p['payload_sha256']:raise ValueError('Payload checksum')
            with np.load(BytesIO(raw),allow_pickle=False) as a:xy=a['detected_xy'].copy()
            d=pdist(xy);counts=np.histogram(d,bins=[5,10,20,30,50,75,100])[0]
            geometry.append(dict(valid_time=str(p['valid_time']),x_span_km=float(np.ptp(xy[:,0])),
                y_span_km=float(np.ptp(xy[:,1])), occupied_25km_tiles=len(np.unique((xy//25).astype(int),axis=0)),
                minimum_pairs_5_to_100km=int(counts.min()),payload_sha256=p['payload_sha256']))
        row['geometry_samples']=geometry
        row['median_x_span_km']=float(np.median([g['x_span_km'] for g in geometry]))
        row['median_y_span_km']=float(np.median([g['y_span_km'] for g in geometry]))
        row['median_tiles']=float(np.median([g['occupied_25km_tiles'] for g in geometry]))
        row['minimum_sample_bin_pairs']=min(g['minimum_pairs_5_to_100km'] for g in geometry)
        row['eligible']=bool(row['complete_fraction']>=.95 and row['cap_fraction']<.05 and row['p25_detected']>=100
            and min(row['median_x_span_km'],row['median_y_span_km'])>=150 and row['median_tiles']>=30
            and row['minimum_sample_bin_pairs']>=30)
        row['score']=(row['median_detected_rank']-.75)**2+(row['median_war_rank']-.75)**2
    candidates=sorted([r for r in rows if r['eligible']],key=lambda r:(r['score'],r['storm_id']))
    if not candidates:raise ValueError('No eligible candidate: review stated criteria, do not silently relax')
    chosen=candidates[0];sid=chosen['storm_id']
    # Select one coherent observed parameter vector nearest the event's coordinate-wise
    # medians in within-event percentile space; do not combine incompatible moments.
    fs=[f for f in fields[sid] if f['status']=='data' and all(f.get(k) is not None and np.isfinite(f[k]) for k in
        ['latent_mean_db','latent_stdev_db','beta_1','beta_2','rain_fraction'])]
    keys=['latent_mean_db','latent_stdev_db','beta_1','beta_2','rain_fraction']
    def centrality(f):
        return sum(((np.sum(np.array([v[k] for v in fs])<f[k])+.5*np.sum(np.array([v[k] for v in fs])==f[k]))/len(fs)-.5)**2 for k in keys)
    f=min(fs,key=lambda f:(centrality(f),f['valid_time']))
    ps=[p for p in pairs[sid] if p['outcome']=='vectors' and p['accepted_summary']['sample_count']>=20]
    motion={}
    for name in ['mean_velocity_m_s','stdev_velocity_m_s']:
        motion[name]=np.median([p['accepted_summary'][name] for p in ps],axis=0).tolist()
    source=db.field_parameters.find_one({'_id':f['_id']})
    source.pop('_id'); source.pop('spectrum',None)
    source['metadata']={'parameter_role':'estimation','domain':'syd_1km','product':'qpe','valid_time':str(f['valid_time'])}
    manifest=dict(schema_version=1,source_run=run['_id'],source_manifest_sha256=run['manifest_sha256'],
        source_field_run='syd_2025_fields_v1',tercile_thresholds=cut,selected=chosen,
        selected_rain_time=str(f['valid_time']),rain_parameters=clean(source),motion=motion,
        lk_parameters=run['manifest']['lk_parameters'],ranking_sha256=digest(rows),
        rule='Upper tercile of event median detected count and WAR; complete>=.95, cap<.05, p25 count>=100, median x/y span>=150km, median occupied25km tiles>=30, all sampled lag bins>=30pairs; closest to (.75,.75) equal-storm midranks; storm_id tie break.',
        representative_field_rule='Minimum sum squared within-event midrank distance to .5 over latent mean/stdev, WAR, beta1/beta2; earliest tie break.')
    atomic_json(out/'selection.json',manifest)
    atomic_json(out/'storm_ranking.json',clean(rows))
    columns=[k for k in rows[0] if k!='geometry_samples']
    columns=list(dict.fromkeys(k for r in rows for k in r if k!='geometry_samples'))
    with (out/'storm_ranking.csv').open('w') as h:
        w=csv.DictWriter(h,fieldnames=columns);w.writeheader();w.writerows({k:v for k,v in r.items() if k!='geometry_samples'} for r in rows)
    print(json.dumps(dict(selected=chosen, thresholds=cut,rain_time=str(f['valid_time']),motion=motion,eligible=len(candidates)),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=DEFAULT);select(p.parse_args().output)
