"""Generate reproducible July case comparisons and archived reference samples."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
import json
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import distance_transform_edt, map_coordinates
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
from pysteps import extrapolation
from pysteps.cascade.bandpass_filters import filter_gaussian
from pysteps_param import get_db, get_rainfield_np, make_nc_name, get_transformer, gen_calibrated_stoch_field
from pysteps_param.db.core.state_io import get_oflow_state
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk
from pysteps_param.rain_stats_compute import power_spectrum_1D
from pysteps_param.steps_params import StepsParameters
from pysteps_param import shared_utils
from pysteps_param_bom_cases.event_lk import research_lk_parameters
from psteps_advect.e2_sources import E1, RUNS
from psteps_advect.e2_numerics import power_law_motion
from psteps_advect.e2_placement import centre_rain
from psteps_advect.e5_evolution import sequence, parameters
from psteps_advect.spatial_structure import EDGES
from plot_e1_july_eulerian import METHOD, CONFIG, STORM

OUT = RUNS / 'paper/july_synthetic_supplement_v1'
TIME = datetime(2025, 7, 2)
MEMBERS = 36
THRESHOLDS = np.geomspace(1, 80, 55)
DISTANCES = np.arange(0, 31, 1.)
BAND = filter_gaussian((250, 250), 7)
TRANSFORM = get_transformer('dB', threshold=1.)
SETTINGS = research_lk_parameters()


def radar(db, time):
    name = make_nc_name('syd_1km', 'qpe', time, None, None)
    rain, meta = get_rainfield_np(db, name, missing_as_nan=True)
    assert meta['units'] == 'mm/h' and meta['valid_time'].replace(tzinfo=None) == time
    return TRANSFORM.transform(rain), name


def tracks(before, after):
    sparse = extract_sparse_vectors(np.stack([after, before]), parameters=SETTINGS)
    keep = ~sparse.outlier_mask
    return sparse.xy[keep], sparse.uv[keep] / .3


def coverage(field, xy):
    rows, cols = np.where(field >= 0)
    if not len(rows):
        return np.full(len(DISTANCES), np.nan)
    if not len(xy):
        return np.zeros(len(DISTANCES))
    d = np.sort(cKDTree(xy).query(np.column_stack((cols, rows)))[0])
    return np.searchsorted(d, DISTANCES, side='right') / len(d)


def diagnostics(before, after):
    xy, uv = tracks(before, after)
    # Backward velocities connect later pixel centres to their earlier sources.
    flow = interpolate_accepted_lk(xy, uv, after.shape, pixel_size_metres=1000.)
    yy, xx = np.indices(after.shape)
    prior = map_coordinates(before.astype(float), [yy + .3*flow[1], xx + .3*flow[0]],
                            order=1, mode='constant', cval=np.nan)
    valid = np.isfinite(prior) & np.isfinite(after)
    interior = distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1] >= 10
    def levels(a):
        centred = np.where(valid, a - a[valid].mean(), 0.)
        return np.fft.irfft2(BAND['weights_2d'] * np.fft.rfft2(centred), s=a.shape, axes=(-2,-1))
    corr = [np.corrcoef(a[interior], b[interior])[0, 1] for a,b in zip(levels(after), levels(prior))]
    wet = 10**(after[after >= 0]/10.)
    spectrum, _ = power_spectrum_1D(after, 15.)
    h = pdist(xy)
    counts = np.histogram(h, EDGES)[0]
    gamma = []
    for component in uv.T:
        ss = np.histogram(h, EDGES, weights=.5*pdist(component[:,None])**2)[0]
        gamma.append(np.divide(ss, counts, out=np.full(len(ss),np.nan), where=counts>0))
    return dict(after=after, xy=xy, forward=-flow, wet=len(wet)/np.isfinite(after).sum(),
                exceed=np.array([(wet>=t).mean() for t in THRESHOLDS]), psd=spectrum.psd.values,
                wave=10**(-spectrum.psd_bins.values/10), corr=corr, gamma=gamma, counts=counts,
                coverage=coverage(after, xy))


def july_matern_motion(i, mean, sd, inside):
    """Stage 1 Matérn transfer with the Stage 2 paired crop-noise convention."""
    from scipy.fft import rfft2, irfft2

    n = 750
    crop = np.s_[250:500, 250:500]
    freq2 = (2*np.pi)**2 * (np.fft.fftfreq(n)[:, None]**2 + np.fft.rfftfreq(n)[None, :]**2)
    nu, rho = 0.20, 100.
    amplitude = (2*nu/rho**2 + freq2)**(-(nu+1)/2)
    amplitude[0, 0] = 0.
    mass = 2*(amplitude[:, 1:-1]**2).sum() + (amplitude[:, [0,-1]]**2).sum()
    amplitude *= n / np.sqrt(mass)
    halo = np.random.default_rng([20261204, i, 2])
    fields = []
    for m, s in zip(mean, sd):
        noise = halo.standard_normal((n, n))
        noise[crop] = inside.standard_normal((250, 250))
        z = irfft2(rfft2(noise)*amplitude)[crop]
        fields.append(m + s*((z - z.mean()) / z.std()))
    return np.array(fields)


def member(args, *, matern=False, directory=None):
    i, rp, mean, sd, lag = args
    cv2.setNumThreads(1)
    target = (directory or OUT) / f'member_{i:02}.npz'
    base = StepsParameters(metadata={'experiment':'July supplement'}, **rp)
    def generate(stream):
        return gen_calibrated_stoch_field(base,250,250,1.,15.,0.,rng=stream,zerovalue=-.1).field
    streams = [np.random.default_rng([20261203,i,k]) for k in range(3)]
    raw = generate(streams[0])
    seed, _ = centre_rain(np.where(raw>0,raw,-.1))
    if matern:
        motion = july_matern_motion(i, mean, sd, streams[1])
        np.testing.assert_allclose(motion.mean((1, 2)), mean, atol=1e-12)
        np.testing.assert_allclose(motion.std((1, 2)), sd, atol=1e-12)
    else:
        motion = power_law_motion(2.7, mean, sd, streams[1])
    innovations = [generate(streams[2]) for _ in range(13)]
    flow = motion*.3
    coords = shared_utils.prepare_advection_coordinates(flow,2)
    before, after, _ = sequence(seed,flow,parameters(rp,lag),innovations,BAND,coords)
    control = extrapolation.get_method('semilagrangian')(before,flow,1,outval=np.nan,
            n_iter=1,interp_order=1,map_coordinates_mode='constant')[0]
    after[~np.isfinite(control)] = np.nan
    # E5 scores native fields, including subthreshold texture. Retain that check.
    native_result = diagnostics(before, after)
    def radar_threshold(field):
        return np.where(field < 0, -.1, field)
    before = radar_threshold(before)
    result = diagnostics(before, radar_threshold(after))
    if matern:
        result['latent_velocity_m_s'] = motion
    result['native_gamma'] = native_result['gamma']
    result['control_corr'] = diagnostics(before, radar_threshold(control))['corr']
    if i >= 2:
        for key in ['after','xy','forward']:
            del result[key]
    np.savez_compressed(target, **result)
    return i


def context():
    db = get_db(target_db='BOM')
    groups = defaultdict(list)
    for line in (E1/'per_time.jsonl').open():
        r = json.loads(line)
        if r['source_outcome']=='vectors' and r['actual_interval_seconds']==300:
            groups[r['storm_id']].append(r['valid_time'])
    samples = []
    for storm,times in sorted(groups.items()):
        time = datetime.fromisoformat(sorted(times)[len(times)//2])
        after,_ = radar(db,time)
        before,_ = radar(db,time-timedelta(minutes=5))
        xy,_ = tracks(before,after)
        samples.append(('Radar',storm,time.isoformat(), float((after>=0).sum()/np.isfinite(after).sum()),
                        float(coverage(after,xy)[10])))
    for label,run,pattern in [('E2','e2_ok_main_v1','*_b2.7_a1.00.npz'),
                              ('E5','e5_evolution_main_v1','*_b2.7_a0.75_median_evolving.npz')]:
        for path in sorted((RUNS/'paper/lk_response'/run/'pairs').glob(pattern)):
            with np.load(path) as z:
                after = z['after_dbr']
                xy = z['xy'][~z['outlier_mask']]
                samples.append((label,path.stem,'', float((after>=0).sum()/np.isfinite(after).sum()),
                                float(coverage(after,xy)[10])))
    (OUT/'context.json').write_text(json.dumps(samples))


def main():
    global OUT,TIME
    parser=argparse.ArgumentParser()
    parser.add_argument('--circulation',action='store_true')
    circulation=parser.parse_args().circulation
    if circulation:
        OUT=OUT.with_name('july_circulation_supplement_v1')
        entries=json.loads((OUT/'selection.json').read_text())
        selected=max((r for r in entries if r['best']),key=lambda r:abs(r['best']['speed']))
        TIME=datetime.fromisoformat(selected['time'])
    cv2.setNumThreads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    db = get_db(target_db='BOM')
    after,name = radar(db,TIME)
    before,_ = radar(db,TIME-timedelta(minutes=5))
    archived,_ = get_oflow_state(db,name,expected_method=METHOD,expected_configuration_sha256=CONFIG)
    fit = db.client.BOM_advection.field_parameters.find_one(dict(run_id='syd_2025_fields_v1',storm_id=STORM,valid_time=TIME))
    native = db.params.find_one({'metadata.valid_time':TIME,'metadata.archive.run_id':'syd_2025_archive_v2'})
    rp = dict(mean_db=fit['latent_mean_db'],stdev_db=fit['latent_stdev_db'],
              rain_fraction=fit['rain_fraction'],beta_1=fit['beta_1'],beta_2=fit['beta_2'])
    assert fit['scale_break_km']==15 and np.isclose((after>=0).mean(),rp['rain_fraction'])
    mean,sd = archived.mean((1,2)),archived.std((1,2))
    lag = native['corl_zero']
    (OUT/'inputs.json').write_text(json.dumps(dict(time_utc=TIME.isoformat(),parameters=rp,
        mean=mean.tolist(),sd=sd.tolist(),lag_minutes=lag,members=MEMBERS,field_id=str(fit['_id']))))
    np.savez_compressed(OUT/'radar.npz',**diagnostics(before,after))
    with ProcessPoolExecutor(max_workers=7) as pool:
        archive = None if circulation else pool.submit(context)
        for i in pool.map(member,[(i,rp,mean,sd,lag) for i in range(MEMBERS)]):
            print('Completed member',i,flush=True)
        if archive is not None:
            archive.result()


if __name__ == '__main__':
    main()
