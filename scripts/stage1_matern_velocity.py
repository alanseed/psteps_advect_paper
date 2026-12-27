"""Calibrate the Gaussian8-filtered Matérn prior to Sydney sparse LK curves."""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
from datetime import datetime
import json
import shutil
import warnings

import gridfs
import numpy as np
import pandas as pd
from scipy.fft import rfft2, irfft2
from scipy.ndimage import map_coordinates, gaussian_filter
from pysteps_param import get_db
from psteps_advect.spatial_structure import EDGES, field_variograms
from psteps_advect.e2_numerics import gaussian_kernel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/stage1_matern_velocity_v1"
ARCH = Path.home() / "data/alan/psteps_advect_data/runs/lk_variograms/spatial_structure_v1"
SEED, N = 2026120408, 750
OFFSET = (N-250)//2
BASE = (.8802, 39.16)
GRID = [(nu, rho) for nu in (.2, .5, BASE[0], 1.5) for rho in (12., 24., BASE[1], 65., 100.)]
PRIMARY = (EDGES[:-1] >= 30) & (EDGES[1:] <= 100)
SHORT = (EDGES[:-1] >= 5) & (EDGES[1:] <= 30)
FREQ2 = (2*np.pi)**2 * (np.fft.fftfreq(N)[:, None]**2 + np.fft.rfftfreq(N)[None, :]**2)


def response():
    kernel = gaussian_kernel(8.)
    a = np.zeros(N)
    h = len(kernel)//2
    a[np.arange(-h,h+1)%N] = kernel
    return np.fft.fft(a).real[:, None]*np.fft.rfft(a).real[None, :]


def transfer(nu, rho):
    amp = (2*nu/rho**2 + FREQ2)**(-(nu+1)/2)
    amp[0, 0] = 0.
    mass = 2*(amp[:, 1:-1]**2).sum() + (amp[:, [0,-1]]**2).sum()
    return amp * (N/np.sqrt(mass))


def pairs(xy):
    i, j = np.triu_indices(len(xy), 1)
    h = np.linalg.norm(xy[i]-xy[j], axis=1)
    keep = (h > 0) & (h <= EDGES[-1])
    b = np.minimum(np.searchsorted(EDGES,h[keep],side="right")-1,len(EDGES)-2)
    return i[keep], j[keep], b, np.bincount(b, minlength=len(EDGES)-1)


def empirical(y, geom):
    i,j,b,n = geom
    total = np.bincount(b, weights=(y[i]-y[j])**2, minlength=len(n))
    return np.divide(total, 2*y.var()*n, where=n>=30, out=np.full(len(n),np.nan))


def avg(a, w):
    return np.nansum(a*w[:,None],axis=0)/np.where(
        (den:=np.sum(np.isfinite(a)*w[:,None],axis=0))>0,den,np.nan)


def prepare():
    provenance = json.loads((ROOT/"figs/lk_variogram_provenance.json").read_text())
    for key in ("summary.json","field_statistics.npz"):
        assert sha256((ARCH/key).read_bytes()).hexdigest() == provenance["sha256"][key]
    summary = json.loads((ARCH/"summary.json").read_text())
    db = get_db(target_db="BOM").client.BOM_advection
    fs = gridfs.GridFS(db, collection="sparse_oflow")
    with np.load(ARCH/"field_statistics.npz") as a:
        ids, si, times = (a[k] for k in ("storm_ids","storm_index","valid_times"))
        obs = a["standardised"][:,0,:,0].astype(float)
        sizes = a["sizes"][:,0]
    inventory, arrays = [], {}
    targets = []
    for split, name in enumerate(("training_storm_ids","holdout_storm_ids")):
        storms = summary[name]
        insplit = np.isin(ids[si],storms)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            targets.append(np.nanmean(obs[insplit],axis=0))
        for s in sorted(storms):
            eligible = np.flatnonzero((ids[si]==s)&(sizes>=20))
            if not len(eligible):
                continue
            rng = np.random.default_rng([SEED, int(np.where(ids==s)[0][0])])
            chosen = rng.choice(eligible,size=min(2,len(eligible)),replace=False)
            for index in chosen:
                t = datetime.fromisoformat(str(times[index]))
                record = db.pairs.find_one(dict(run_id=summary["metadata"]["source_run"],storm_id=s,valid_time=t))
                raw = fs.get(record["payload_id"]).read()
                digest = sha256(raw).hexdigest()
                assert digest==record["payload_sha256"]
                with np.load(BytesIO(raw)) as data:
                    keep = ~data["outlier_mask"]
                    xy = data["xy"][keep].astype(float)
                    v = data["velocity_m_s"][keep]
                assert len(xy)==sizes[index] and np.all((xy>=0)&(xy<=249))
                distances = pairs(xy)
                for c in range(2):
                    np.testing.assert_allclose(empirical(v[:,c].astype(float),distances),obs[index,c],
                                               rtol=3e-5,atol=1e-6,equal_nan=True)
                key = str(index)
                arrays[key] = xy
                inventory.append(dict(row=index,split=split,storm=s,time=str(t),n=len(xy),
                    weight=len(eligible)/len(chosen),payload_sha256=digest))
    np.savez_compressed(OUT/"geometry.npz",**arrays)
    np.savez_compressed(OUT/"targets.npz",target=targets)
    pd.DataFrame(inventory).to_csv(OUT/"inventory.csv",index=False)


def simulate(split, candidates, members):
    rows = pd.read_csv(OUT/"inventory.csv").query("split == @split")
    target = np.load(OUT/"targets.npz")["target"][split]
    op = response()
    filters = [transfer(*p)*op for p in candidates]
    output = np.empty((len(candidates),len(rows),members,len(EDGES)-1))
    with np.load(OUT/"geometry.npz") as archive:
        for j, row in enumerate(rows.itertuples()):
            xy = archive[str(row.row)]
            geom = pairs(xy)
            for m in range(members):
                rng = np.random.default_rng([SEED,split,row.row,m,99])
                white = rfft2(rng.normal(size=(N,N)))
                for c, filt in enumerate(filters):
                    field = irfft2(white*filt)
                    y = map_coordinates(field, xy[:,::-1].T+OFFSET,order=1)
                    output[c,j,m] = empirical(y,geom)
                    if j==m==c==0:
                        latent = irfft2(white*transfer(*candidates[c]))
                        expected = gaussian_filter(latent,8.,mode="wrap",truncate=4.)
                        np.testing.assert_allclose(field,expected,atol=1e-11)
                        scipy_curve=field_variograms(xy,np.column_stack([y,y]))[0]["standardised"][0,0]
                        np.testing.assert_allclose(output[c,j,m],scipy_curve,equal_nan=True)
            if (j+1)%40==0:
                print("split",split,"geometries",j+1,"/",len(rows),flush=True)
    np.savez_compressed(OUT/f"simulation_{split}.npz", curves=output, candidates=candidates,
                        rows=rows.row.to_numpy(), target=target)
    scores = []
    for p,a in zip(candidates,output):
        curve = avg(a.mean(axis=1),rows.weight.to_numpy())
        diff = curve-target
        scores.append(dict(nu=p[0],rho=p[1],primary=np.sqrt(np.mean(diff[:,PRIMARY]**2)),
            short=np.sqrt(np.mean(diff[:,SHORT]**2)),
            u=np.sqrt(np.mean(diff[0,PRIMARY]**2)),v=np.sqrt(np.mean(diff[1,PRIMARY]**2))))
    df = pd.DataFrame(scores).sort_values("primary")
    df.to_csv(OUT/f"scores_{split}.csv",index=False)
    return df


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    snapshot=OUT/"experiment_source.py"
    if snapshot.exists() and snapshot.read_bytes()!=Path(__file__).read_bytes():
        raise RuntimeError("Use a fresh output directory for changed experiment code")
    shutil.copyfile(__file__,snapshot)
    prepare()
    dev=simulate(0,GRID,2)
    best=(float(dev.iloc[0].nu),float(dev.iloc[0].rho))
    print("Development selection",best,flush=True)
    simulate(1,list(dict.fromkeys([best,BASE])),16)


if __name__=="__main__":
    main()
