"""Rank hourly July case-study analyses by track-supported 40-km circulation."""
import json
from datetime import datetime,timedelta
import numpy as np
from scipy.spatial import cKDTree
from pysteps_param import get_db
from pysteps_param.db.core.state_io import get_oflow_state
from july_synthetic_diagnostics import E1, STORM, METHOD, CONFIG, radar, tracks, OUT, TIME

ARCHIVE = OUT.with_name('july_circulation_supplement_v1')
ANGLES = np.arange(32)*2*np.pi/32
NORMAL = np.array([np.cos(ANGLES),np.sin(ANGLES)])
TANGENT = np.array([-np.sin(ANGLES),np.cos(ANGLES)])
RADIUS = 40


def strongest(flow,xy):
    from scipy.ndimage import map_coordinates
    best=None
    tree=cKDTree(xy)
    for y in range(40,210,10):
        for x in range(40,210,10):
            points=RADIUS*NORMAL+np.array([[x],[y]])
            near=tree.query(points.T)[0]<=15
            if min(near.reshape(4,8).sum(axis=1))<4:
                continue
            values=np.array([map_coordinates(f,points[::-1],order=1) for f in flow])
            tangential=((values-values.mean(axis=1,keepdims=True))*TANGENT).sum(axis=0)
            speed=float(tangential.mean())
            if np.min(np.sign(speed)*tangential.reshape(4,8).mean(axis=1))<=0:
                continue
            if best is None or abs(speed)>abs(best['speed']):
                best=dict(x=x,y=y,speed=speed,near=int(near.sum()))
    return best


def main():
    ARCHIVE.mkdir(exist_ok=True)
    db=get_db(target_db='BOM')
    rows=[]
    for line in (E1/'per_time.jsonl').open():
        r=json.loads(line)
        if r['storm_id']!=STORM or r['source_outcome']!='vectors' or r['actual_interval_seconds']!=300:
            continue
        t=datetime.fromisoformat(r['valid_time'])
        if t.minute: continue
        after,name=radar(db,t)
        before,_=radar(db,t-timedelta(minutes=5))
        # Archived forward analysis uses origins in the earlier frame.
        xy,_=tracks(after,before)
        flow,_=get_oflow_state(db,name,expected_method=METHOD,expected_configuration_sha256=CONFIG)
        s=strongest(flow,xy)
        rows.append(dict(time=t.isoformat(),best=s))
    (ARCHIVE/'selection.json').write_text(json.dumps(rows,indent=2))
    print(sorted([r for r in rows if r['best']],key=lambda r:-abs(r['best']['speed']))[:10])
    print('Original', [r for r in rows if r['time']==TIME.isoformat()])
if __name__=='__main__':
    main()
