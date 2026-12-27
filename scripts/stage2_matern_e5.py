"""Targeted E5 replay with the adopted Matérn field and original E5 forcing."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import shutil
import cv2
import numpy as np
from scipy.fft import rfft2, irfft2
from pysteps import extrapolation
from psteps_advect import e5_evolution as e5
from psteps_advect.e2_numerics import power_law_motion
from stage1_matern_velocity import transfer, N, OFFSET
from psteps_advect.e2_sources import checksum, serial
from psteps_advect.cases_io import atomic_json

ROOT=Path(__file__).resolve().parents[1]
PARENT=Path.home()/"data/alan/psteps_advect_data/runs/paper/lk_response/e5_evolution_main_v1"
OUT=ROOT/"results/stage2_matern_e5_v1"
BLOCKS=(0,8,16,24)
AMPS=(.75,1.5)
NU,RHO=.2,100.


def motion_anomalies(job):
    inside=np.random.default_rng(job["motion_seed"])
    halo=np.random.default_rng([20261204,job["environment"],job["block"],2])
    crop=np.s_[OFFSET:OFFSET+250,OFFSET:OFFSET+250]
    fields=[]
    for _ in range(2):
        noise=halo.standard_normal((N,N))
        noise[crop]=inside.standard_normal((250,250))
        z=irfft2(rfft2(noise)*transfer(NU,RHO))[crop]
        fields.append((z-z.mean())/z.std())
    return np.array(fields)


def run_block(job):
    cv2.setNumThreads(1)
    c=json.loads((PARENT/"experiment.json").read_text())
    sources=c["sources"]
    env=job["environment"]
    block=job["block"]
    prefix=f"e{env}_m{block:03d}"
    rp=next(e["rain_parameters"] for e in sources["environments"] if e["environment"]==env)
    base=e5.StepsParameters(metadata={"experiment":"E5"},**rp)
    rng=np.random.default_rng([2026112605,env,block,17])
    innovations=[e5.gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=rng,zerovalue=-.1).field for _ in range(13)]
    innovation_hashes=[e5.checksum_bytes(a) for a in innovations]
    band=e5.filter_gaussian((250,250),7)
    z=motion_anomalies(job)
    mean=np.array(sources["mean_velocity_m_s"])
    for amp in AMPS:
        oldkey=f"{prefix}_b2.7_a{amp:.2f}"
        key=f"{prefix}_a{amp:.2f}"
        input_record=next(x for x in c["inputs"] if x["key"]==oldkey)
        path=Path(input_record["path"])
        assert checksum(path)==input_record["sha256"]
        sd=np.array(sources["sd_reference_m_s"])*amp
        with np.load(path) as old:
            seed=old["before_dbr"]
            np.testing.assert_allclose(power_law_motion(2.7,mean,sd,job["motion_seed"]),old["prescribed_velocity"],atol=1e-12)
        motion=z*sd[:,None,None]+mean[:,None,None]
        np.testing.assert_allclose(motion.mean((1,2)),mean,atol=1e-12)
        np.testing.assert_allclose(motion.std((1,2)),sd,atol=1e-12)
        flow=motion*.3
        coords=e5.shared_utils.prepare_advection_coordinates(flow,2)
        for rate,minutes in c["rates"].items():
            anchor=PARENT/"pairs"/f"{oldkey}_{rate}_transport.json"
            reference=json.loads(anchor.read_text())
            assert reference["innovation_hashes"]==innovation_hashes
            assert reference["seed_field_sha256"]==e5.checksum_bytes(seed)
            if all(e5.checkpoint(OUT,f"{key}_{rate}_{cond}") for cond in ("transport","evolving")):
                continue
            before,evolved,steps=e5.sequence(seed,flow,e5.parameters(rp,minutes),innovations,band,coords)
            images,back=e5.extrapolation.get_method("semilagrangian")(before,flow,1,outval=np.nan,
                return_displacement=True,n_iter=1,interp_order=1,map_coordinates_mode="constant")
            control=images[0]
            evolved[~np.isfinite(control)]=np.nan
            for condition,after in (("transport",control),("evolving",evolved)):
                name=f"{key}_{rate}_{condition}"
                if e5.checkpoint(OUT,name):
                    continue
                arrays,record=e5.measure(before,after,back,sources["lk_parameters"])
                arrays.update(before_dbr=before,after_dbr=after,backward_displacement=back,prescribed_velocity=motion)
                record.update(key=name,environment=env,block=block,amplitude=amp,rate=rate,condition=condition,
                    innovation_hashes=innovation_hashes,seed_field_sha256=reference["seed_field_sha256"],
                    source_e2_sha256=input_record["sha256"],baseline_key=f"{oldkey}_{rate}_{condition}",
                    updates=steps,nu=NU,rho_km=RHO)
                e5.publish(OUT,name,arrays,record)
    return prefix


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    c=json.loads((PARENT/"experiment.json").read_text())
    jobs=[j for j in c["jobs"] if j["block"] in BLOCKS]
    assert len(jobs)==24
    files=[Path(__file__),ROOT/"scripts/stage1_matern_velocity.py",Path(e5.__file__),
           ROOT/"src/psteps_advect/e2_backward.py",ROOT/"src/psteps_advect/e2_numerics.py",PARENT/"experiment.json"]
    manifest=dict(jobs=jobs,amplitudes=AMPS,nu=NU,rho_km=RHO,rates=c["rates"],sources={str(p):checksum(p) for p in files})
    with e5.exclusive(OUT/".lock"):
        frozen=OUT/"manifest.json"
        if frozen.exists():
            assert json.loads(frozen.read_text())==serial(manifest)
        else:
            atomic_json(frozen,serial(manifest))
            for p in files: shutil.copyfile(p,OUT/p.name)
        with ProcessPoolExecutor(max_workers=8) as pool:
            for i,res in enumerate(as_completed([pool.submit(run_block,j) for j in jobs]),1):
                print(i,len(jobs),res.result(),flush=True)


if __name__=="__main__":
    main()
