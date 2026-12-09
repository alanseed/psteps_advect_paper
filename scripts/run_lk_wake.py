"""Compare direct kriging with supported-anomaly updates using the frozen Sydney wheel."""
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from pathlib import Path

import cv2
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from pysteps_param.advection import track_backward_lk
from pysteps_param.advection._kriging import OrdinaryKriging
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk, matern_ok_parameters

BANK = Path.home()/'data/alan/psteps_advect_data/runs/paper/lk_wake_update_v1'
SETTINGS = matern_ok_parameters()
GRID = np.indices((250,250))[::-1].reshape(2,-1).T
METHODS = ('direct','persistence','one_step','recursive','undamped')


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def sample(field, xy):
    return np.column_stack([map_coordinates(c,xy.T[::-1],order=1,prefilter=False,
                                            mode='constant',cval=np.nan) for c in field])


def mean_model(xy, uv):
    return OrdinaryKriging.fit(xy,uv,**{k:v for k,v in SETTINGS.items() if k!='chunk_size'})


def correct(xy,uv,model,backgrounds):
    """Solve all three zero-mean residual kriging problems with the same factorisation."""
    cov = model.correlation(cdist(xy,xy))
    cov.flat[::len(xy)+1] += SETTINGS['nugget_to_sill_ratio']+SETTINGS['diagonal_jitter']
    residual = np.column_stack([uv-sample(b,xy) for b in backgrounds])
    coeff = cho_solve(cho_factor(cov,lower=True),residual)
    parts = [model.correlation(cdist(chunk,xy)) @ coeff for chunk in np.array_split(GRID,16)]
    increment = np.vstack(parts).T.reshape(len(backgrounds),2,250,250)
    return [b+d for b,d in zip(backgrounds,increment)]


def errors(references, fields, mask):
    n = int(mask.sum())
    if not n:
        return dict(n=0)
    return dict(n=n,**{key:{m:float(np.sqrt(np.square((field-ref)[:,mask]).sum(0).mean()))
               for m,field in fields.items()} for key,ref in references.items()})


def run(path):
    cv2.setNumThreads(1)
    case = path.stem
    identity = dict(input_sha256=checksum(path),runner_sha256=checksum(Path(__file__)))
    if identity['input_sha256'] != json.loads(path.with_suffix('.input.json').read_text())['sha256']:
        raise ValueError('Input hash mismatch')
    output = path.with_suffix('.scores.json')
    if output.exists():
        record=json.loads(output.read_text())
        if record['identity']!=identity: raise ValueError('Stale score checkpoint')
        return record
    with np.load(path) as z:
        rain, truth = z['rain'], z['backward']
    origin = datetime(2000,1,1,tzinfo=timezone.utc)  # synthetic relative clock, first frame is update 11
    history = None
    positions = []
    rows = []
    snap = {}
    for i in range(1,len(rain)):
        step = i-2  # i=2 is the initial accepted field at update 13
        track = track_backward_lk(rain[i-1],rain[i],previous_valid_time=origin+timedelta(minutes=5*(i-1)),
                    valid_time=origin+timedelta(minutes=5*i),pixel_size_metres=1000.,history=history)
        history = track.history
        if step < 0: continue
        assert track.selection_reason=='frozen_rule'
        all_xy = track.tracks.xy
        xy, uv = all_xy[track.retained], track.tracks.uv[track.retained].astype(float)
        model = mean_model(xy,uv)
        current = track.backward_displacement_km
        support = cKDTree(xy).query(GRID)[0].reshape(250,250)<=10.
        g = model.component_means[:,None,None]
        if step == 0:
            last = np.where(support,0,-1)
            saved = np.where(support,current-g,0.)
            saved_undamped = saved.copy()
            positions.append(np.zeros(2))
        else:
            positions.append(positions[-1]+g[:,0,0])
            distances = np.linalg.norm(positions[-1]-np.asarray(positions),axis=1)
            travel = distances[last.clip(min=0)]
            weight = np.where(last>=0,model.correlation(travel),0.)
            one_bg = g+model.correlation(np.linalg.norm(g))*np.where(previous_support,prev-prev_g,0.)
            damp_bg = g+weight*saved
            undamp_bg = g+saved_undamped
            one,damped,undamped = correct(xy,uv,model,[one_bg,damp_bg,undamp_bg])
            if step==1: np.testing.assert_allclose(one,damped,atol=1e-12,rtol=0)
            available = np.isfinite(rain[i])
            wet = available & (rain[i]>=1.)
            sampled_truth = sample(truth,all_xy)
            truth_ok = np.isfinite(sampled_truth).all() and (sample(available[None].astype(float),all_xy)>=1-1e-10).all()
            fields = dict(zip(METHODS,[current,prev,one,damped,undamped]))
            refs = dict(native=truth)
            if truth_ok:
                refs['reference'] = interpolate_accepted_lk(all_xy,sampled_truth,wet.shape,pixel_size_metres=1000.)
            lost, regained = previous_support & ~support, ~previous_support & support
            masks = dict(wet=wet,lost_wet=wet&lost,regained_wet=wet&regained,continuing_wet=wet&support&previous_support)
            wake = (last>=0)&~support
            masks.update(wake_wet=wake&wet,wake_dry=wake&available&~wet)
            for age in range(1,5):
                masks[f'wake_age_{age}'] = wake & available & ((step-last)==age)
            for a,b in ((0,5),(5,10),(10,20),(20,np.inf)):
                masks[f'wake_km_{a}_{b}'] = wake & available & (travel>=a)&(travel<b)
            row = dict(step=step, retained=len(xy),tracks=len(all_xy), global_km=g.ravel().tolist(),
                       truth_ok=bool(truth_ok),regions={k:errors(refs,fields,m) for k,m in masks.items()},
                       wake_background_weight=float(weight[wake&available].mean()) if (wake&available).any() else None)
            rows.append(row)
            if case.startswith(('e0_m000','e2_m000','e4_m000')) and step==4:
                snap=dict(xy=xy,uv=uv,all_xy=all_xy,truth=truth,background=damp_bg,field=damped,
                          last=last.copy(),positions=np.array(positions),saved=saved.copy(),g=g,wet=wet,
                          reference=refs.get('reference',np.array([])))
            saved[:,support] = (damped-g)[:,support]
            saved_undamped[:,support] = (undamped-g)[:,support]
            last[support] = step
        prev,prev_g,previous_support = current,g,support
    if snap:
        np.savez_compressed(BANK/(case+'.check.npz'),**snap)
    record=dict(identity=identity,case=case,environment=int(case[1]),rate=case.split('_')[-1],rows=rows)
    temp=output.with_suffix('.tmp')
    temp.write_text(json.dumps(record,allow_nan=False))
    temp.replace(output)
    return record


if __name__=='__main__':
    paths=sorted(p for p in BANK.glob('e*.npz') if '.check.' not in p.name)
    assert len(paths)==36
    with ProcessPoolExecutor(8) as pool:
        for result in pool.map(run,paths):
            print(result['case'],flush=True)
