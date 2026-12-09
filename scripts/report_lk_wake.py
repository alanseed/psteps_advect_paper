"""Summarise paired wake-update scores and independently verify fourth-step fields."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import gamma, kv
from scipy.interpolate import RegularGridInterpolator
from run_lk_wake import BANK, METHODS, checksum

ENVS=(0,2,4)


def summarise(records, region='wet', reference='reference', step=None, rate=None):
    groups = {e:[] for e in ENVS}
    intervals = pixels = 0
    for record in records:
        if rate and rate!=record['rate']: continue
        scores = []
        for r in record['rows']:
            area = r['regions'][region]
            if (step and step!=r['step']) or reference not in area: continue
            scores.append([area[reference][m] for m in METHODS])
            intervals += 1
            pixels += area['n']
        if scores:
            groups[record['environment']].append(np.mean(scores,axis=0))
    grouped=[np.array(v) for v in groups.values() if len(v)]
    if not grouped: return dict(intervals=0)
    rmse = np.mean([g.mean(axis=0) for g in grouped],axis=0)
    rng = np.random.default_rng(20261209)
    draws = [g[rng.integers(len(g),size=(10000,len(g)))].mean(axis=1) for g in grouped]
    boot = np.mean(draws,axis=0)
    contrasts = {}
    for i in (0,1,2,4):
        contrasts[METHODS[i]+'_minus_recursive'] = dict(gain=rmse[i]-rmse[3],
            interval=np.quantile(boot[:,i]-boot[:,3],[.025,.975]).tolist())
    return dict(intervals=intervals,pixel_times=pixels,sequences=sum(map(len,grouped)),
                environments=len(grouped),rmse=dict(zip(METHODS,rmse)),contrasts=contrasts)


def cov(h):
    z=np.sqrt(.46)*h/120.
    v=np.ones_like(z)
    use=z>0
    v[use]=2**.77/gamma(.23)*z[use]**.23*kv(.23,z[use])
    return v


def verify(path,record):
    with np.load(path) as z:
        xy=z['xy']
        last=z['last']
        p=z['positions']
        distance=np.linalg.norm(p[-1]-p[last.clip(min=0)],axis=-1)
        # The production lookup is linear on a 0.02 km grid.
        axis=np.arange(30001)*.02
        values=cov(axis)
        weight=np.where(last>=0,np.interp(distance,axis,values),0.)
        bg=z['g']+z['saved']*weight
        np.testing.assert_allclose(bg,z['background'],atol=1e-10,rtol=0)
        coords=(np.arange(250),np.arange(250))
        local=RegularGridInterpolator(coords,bg.transpose(1,2,0))(xy[:,::-1])
        c=np.interp(cdist(xy,xy),axis,values)+np.eye(len(xy))*(.7722155247954949+1e-8)
        coeff=np.linalg.solve(c,z['uv']-local)
        # Enumerate target pixels in row/column order, independent of runner grid.
        yy,xx=np.indices((250,250))
        targets=np.stack([xx.ravel(),yy.ravel()],axis=-1)
        parts=[np.interp(cdist(xy,chunk),axis,values).T@coeff for chunk in np.array_split(targets,25)]
        field=bg+np.concatenate(parts).T.reshape(2,250,250)
        np.testing.assert_allclose(field,z['field'],atol=1e-10,rtol=0)
        wet=z['wet']
        for ref in ('native','reference'):
            target=z['truth'] if ref=='native' else z['reference']
            if target.size:
                error=np.linalg.norm((field-target)[:,wet],axis=0)
                np.testing.assert_allclose(np.linalg.norm(error)/np.sqrt(len(error)),
                    record['rows'][-1]['regions']['wet'][ref]['recursive'],atol=1e-10,rtol=0)


def main():
    records=[json.loads(p.read_text()) for p in sorted(BANK.glob('*.scores.json'))]
    expected = {f"e{e}_m{b:03}_b2.7_a{('0.75','1.50')[b//3%2]}_{('slow','median','fast')[b%3]}"
                for e in ENVS for b in range(12)}
    assert len(records)==36 and {r['case'] for r in records} == expected
    for rec in records:
        path=BANK/(rec['case']+'.npz')
        assert checksum(path)==rec['identity']['input_sha256']
        assert len(rec['rows'])==4
        assert rec['rows'][0]['regions']['wet']['native']['recursive']==rec['rows'][0]['regions']['wet']['native']['one_step']
        if '_m000_' in rec['case']: verify(path.with_suffix('.check.npz'),rec)
    regions=records[0]['rows'][0]['regions']
    result=dict(methods=METHODS,allocation=[r['case'] for r in records],
        all={ref:{reg:summarise(records,reg,ref) for reg in regions} for ref in ('reference','native')},
        by_step={ref:[summarise(records,reference=ref,step=s) for s in range(1,5)] for ref in ('reference','native')},
        by_rate={rate:summarise(records,rate=rate) for rate in ('slow','median','fast')},
        by_environment={e:summarise([r for r in records if r['environment']==e]) for e in ENVS},
        no_full_reference=[(r['case'],s['step']) for r in records for s in r['rows'] if not s['truth_ok']],
        verified='36 input hashes, first update agreement on 36 sequences, independent fourth update for block 0 per environment',
        score_sha256={p.name:checksum(p) for p in sorted(BANK.glob('*.scores.json'))})
    (BANK/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
