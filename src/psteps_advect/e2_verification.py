"""Independent numerical controls and immutable-archive audit for E2."""
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.signal import fftconvolve
from pysteps import extrapolation

from .cases_io import atomic_json
from .e2_sources import checksum, serial
from .e2_numerics import gaussian_kernel, smooth, invert_map, sample, paired_budget, variogram_budget, power_law_motion


def controls():
    rng = np.random.default_rng(2026112607)
    field = power_law_motion(2.7, [2., -1.], [2., 1.5], [20261126,7])
    xy = rng.uniform(70., 180., (100,2))
    checks, max_filter = [], 0.
    for width in [6.,8.,10.]:
        actual, valid = smooth(field, width)
        kernel = gaussian_kernel(width)
        explicit = np.array([fftconvolve(z, np.outer(kernel,kernel), mode='same') for z in field])
        error = float(np.max(abs(explicit[:,valid]-actual[:,valid])))
        assert error < 1e-10
        max_filter = max(max_filter, error)
        constant, complete = smooth(np.broadcast_to(np.array([2.,-1.])[:,None,None], (2,250,250)), width)
        assert np.max(abs(constant[:,complete]-np.array([2.,-1.])[:,None])) < 1e-12
        y = sample(actual,xy)
        losses = [float(np.mean((sample(smooth(field,w)[0],xy)-y)**2)) for w in [6.,8.,10.]]
        assert [6.,8.,10.][np.argmin(losses)] == width
        checks.append(dict(known_sigma_km=width, recovered_sigma_km=[6.,8.,10.][np.argmin(losses)], filter_error=error))
    image = rng.normal(size=(40,40))
    yy, xx = np.indices(image.shape); grid = np.column_stack([xx.ravel(),yy.ravel()]).astype(float)
    for u,v in [(0.,0.),(2.,0.),(-2.,0.),(0.,2.),(0.,-2.)]:
        flow = np.broadcast_to(np.array([u,v])[:,None,None], (2,40,40)).copy()
        after, backward = extrapolation.get_method('semilagrangian')(image,flow,1,outval=np.nan,
            return_displacement=True, n_iter=1, interp_order=1, map_coordinates_mode='constant')
        expected = (xx-u>=0)&(xx-u<=39)&(yy-v>=0)&(yy-v<=39)
        assert np.array_equal(np.isfinite(after[0]),expected)
        assert np.max(abs(after[0][expected]-image[(yy-v).astype(int)[expected],(xx-u).astype(int)[expected]])) < 1e-12
        displacement, info = invert_map(backward, grid)
        valid_source = (grid[:,0]+u>=0)&(grid[:,0]+u<=39)&(grid[:,1]+v>=0)&(grid[:,1]+v<=39)
        assert np.array_equal(info['converged'],valid_source)
        assert not info['failed'].any()
        assert np.max(abs(displacement[valid_source]-[u,v]),initial=0) < 1e-10
    t = sample(field,xy)
    p = sample(smooth(field,8)[0],xy)
    y = p+rng.normal(size=p.shape)*.2+.1*(t-p)
    budget = paired_budget(t,p,y)
    curves, counts = variogram_budget(xy,t,p,y)
    from .spatial_structure import EDGES
    i,j=np.triu_indices(len(xy),1); distances=np.linalg.norm(xy[j]-xy[i],axis=1)
    explicit = np.full_like(curves['e'],np.nan)
    for b,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
        use=(distances>=lo)&(distances<hi)
        if use.sum()>=30:
            explicit[:,b]=np.mean(((y-t)[j[use]]-(y-t)[i[use]])**2/2,axis=0)
    assert np.nanmax(abs(explicit-curves['e'])) < 1e-10
    missing=field.copy();missing[:,100,100]=np.nan
    _, valid=smooth(missing,8)
    assert not valid[100,100] and not valid[100,120]
    # Localized impulse cannot re-enter the opposite side through a Fourier wrap.
    impulse=np.zeros_like(field);impulse[:,100,1]=1.
    filtered, valid=smooth(impulse,8)
    assert np.max(abs(filtered[:,valid])) < 1e-3
    assert np.all(filtered[:,100,150] == 0)
    return dict(passed=True, known_response_checks=checks, maximum_filter_error=max_filter,
        constant_and_zero_translation_controls=5, native_nan_inflow_all_edges=True,
        bounded_inverse_outside_mask=True, missing_kernel_support=True, no_opposite_edge_contribution=True,
        maximum_mse_budget_closure=float(np.max(budget['closure_error'])), explicit_pair_variogram_agreement=True)


def audit(output):
    from .e2_experiment import validate, checkpoint, one_block
    output=Path(output); c=validate(output)
    rows=[json.loads(p.read_text()) for p in sorted((output/'pairs').glob('*.json'))]
    for row in rows:
        checkpoint(output,row['key'])
        with np.load(output/'pairs'/f'{row["key"]}.npz') as z:
            assert np.array_equal(z['eligible'] & z['outlier_mask'],np.zeros_like(z['eligible']))
            assert np.isnan(z['interval_velocity'][:,~z['truth_valid']]).all()
            source=np.stack(np.meshgrid(np.arange(250),np.arange(250)))+z['backward_displacement']
            expected=(source[0]>=0)&(source[0]<=249)&(source[1]>=0)&(source[1]<=249)
            assert np.array_equal(np.isfinite(z['after_dbr']),expected)
            valid=z['eligible']
            if valid.sum() >=20:
                paired_budget(z['predictions'][0,valid],z['predictions'][3,valid],z['velocity_m_s'][valid])
    first_job=c['jobs'][0]
    keys=[r['key'] for r in rows if r['job']==first_job]
    before={k:checksum(output/'pairs'/f'{k}.npz') for k in keys}
    one_block((str(output),c,first_job))
    assert before=={k:checksum(output/'pairs'/f'{k}.npz') for k in keys}
    with tempfile.TemporaryDirectory() as temp:
        temp=Path(temp); altered=dict(c,inventory_sha256='incompatible_source')
        atomic_json(temp/'experiment.json',altered)
        try:
            validate(temp)
        except ValueError as exc:
            assert 'inventory' in str(exc).lower()
        else:
            raise AssertionError('Incompatible source was not rejected')
    report=dict(passed=True, pairs=len(rows), immutable_resume=True, incompatible_source_rejected=True,
                payload_checksums=True, native_inflow_masks=True, retained_acceptance_masks=True,
                signed_budgets=True, controls=controls())
    atomic_json(output/'verification.json',serial(report))
    return report


def audit_centred(output, split=None):
    """Audit a fresh centred backward bank without reading an unopened split."""
    from scipy.ndimage import map_coordinates
    from pysteps_param.advection.sparse import extract_sparse_vectors
    from .e2_backward import endpoint_clearance, direction_controls
    from .e2_experiment import validate, checkpoint, one_block
    from .e2_numerics import METHODS
    output=Path(output);c=validate(output)
    if c.get('tracking_direction')!='backward' or not c.get('rainfall_placement',{}).get('enabled'):
        raise ValueError('Expected a centred backward experiment')
    jobs=[j for j in c['jobs'] if split is None or j['split']==split]
    if not jobs:
        raise ValueError('No jobs in the requested split')
    count=0;rechecks=[];max_filter=0.;paired_shifts={}
    for job in jobs:
        for beta in c['betas']:
            for amp in c['amplitudes']:
                key=f'e{job["environment"]}_m{job["block"]:03d}_b{beta:.1f}_a{amp:.2f}'
                record=checkpoint(output,key)
                if record is None:
                    raise ValueError(f'Incomplete bank: {key}')
                with np.load(output/'pairs'/f'{key}.npz') as z:
                    raw=np.where(z['raw_generator_dbr']>0,z['raw_generator_dbr'],-.1)
                    dy,dx=np.rint((np.array(raw.shape)-1)/2-np.argwhere(raw>0).mean(axis=0)).astype(int)
                    assert record['placement']['shift_xy_pixels']==[int(dx),int(dy)]
                    yy,xx=np.indices(raw.shape)
                    before=map_coordinates(raw,[yy-dy,xx-dx],order=0,mode='constant',cval=-.1,prefilter=False)
                    np.testing.assert_array_equal(z['before_dbr'],before)
                    assert record['placement']['wet_pixels_clipped']==int((raw>0).sum()-(before>0).sum())
                    block=(job['environment'],job['block'])
                    signature=(checksum_bytes(before),int(dx),int(dy))
                    if block in paired_shifts:
                        assert paired_shifts[block]==signature
                    paired_shifts[block]=signature
                    b=z['backward_displacement'];source=np.stack([xx,yy])+b
                    after=map_coordinates(before,[source[1],source[0]],order=1,mode='constant',cval=np.nan,prefilter=False)
                    np.testing.assert_allclose(z['after_dbr'],after,atol=1e-10,equal_nan=True)
                    valid=(source[0]>=0)&(source[0]<=249)&(source[1]>=0)&(source[1]<=249)&np.isfinite(after)
                    np.testing.assert_array_equal(z['truth_valid'],valid)
                    np.testing.assert_allclose(z['interval_velocity'][:,valid],b[:,valid]/.3,atol=1e-12)
                    assert np.isnan(z['interval_velocity'][:,~valid]).all()
                    accepted=~z['outlier_mask'];xy=z['xy'];end=xy+z['tracked_uv_pixels']
                    clearance=np.column_stack([endpoint_clearance(np.isfinite(after),xy),endpoint_clearance(np.isfinite(before),end)])
                    np.testing.assert_allclose(z['endpoint_clearance_pixels'],clearance,atol=1e-12)
                    buffer=(clearance>=10.).all(axis=1)
                    np.testing.assert_array_equal(z['boundary_valid'],buffer)
                    pred=z['predictions'];assert len(pred)==len(METHODS)
                    unbuffered=accepted&z['endpoint_valid']&np.isfinite(pred).all(axis=(0,2))
                    h8=accepted&z['endpoint_valid']&np.isfinite(pred[[0,3]]).all(axis=(0,2))
                    np.testing.assert_array_equal(z['eligible'],unbuffered&buffer)
                    np.testing.assert_array_equal(z['gaussian8_eligible'],h8&buffer)
                    dense=z['interval_velocity'][:,valid]
                    np.testing.assert_allclose(record['variance_truth_m2_s2'],dense.var(axis=1),atol=1e-12)
                    np.testing.assert_allclose(z['prescribed_velocity'].mean(axis=(1,2)),
                                               c['sources']['mean_velocity_m_s'],atol=1e-12)
                    np.testing.assert_allclose(z['prescribed_velocity'].std(axis=(1,2)),
                                               np.array(c['sources']['sd_reference_m_s'])*amp,atol=1e-12)
                    for mask,budget_key in [('eligible','gaussian8_budget'),('gaussian8_eligible','gaussian8_only_budget')]:
                        use=z[mask]
                        if use.sum()>=20:
                            budget=paired_budget(pred[0,use],pred[3,use],z['velocity_m_s'][use])
                            for term in ['mse_e','mse_d','mse_r','cross_dr']:
                                np.testing.assert_allclose(record[budget_key][term],budget[term],atol=1e-12)
                            if mask=='eligible':
                                curves,counts=variogram_budget(xy[use],pred[0,use],pred[3,use],z['velocity_m_s'][use])
                                np.testing.assert_array_equal(z['pair_counts'],counts)
                                for name,value in curves.items():
                                    np.testing.assert_allclose(z['gamma_'+name],value,atol=1e-12,equal_nan=True)
                    if job['block']==0 and beta==2.7 and amp==c['amplitudes'][0]:
                        fresh=extract_sparse_vectors(np.stack([after,before]),parameters=c['sources']['lk_parameters'])
                        for name,actual in [('detected_xy',fresh.detected_xy),('xy',fresh.xy),('tracked_uv_pixels',fresh.uv),('outlier_mask',fresh.outlier_mask)]:
                            np.testing.assert_array_equal(z[name],actual)
                        # Independent nonwrapping convolution at the actual Gaussian8 locations.
                        use=z['gaussian8_eligible'];kernel=gaussian_kernel(8.)
                        explicit=np.array([fftconvolve(np.nan_to_num(a),np.outer(kernel,kernel),mode='same') for a in z['interval_velocity']])
                        error=float(np.max(abs(sample(explicit,xy[use])-pred[3,use]),initial=0.))
                        assert error<1e-10;max_filter=max(max_filter,error)
                        rechecks.append(key)
                count+=1
        if (len(paired_shifts)%16)==0:
            print(f'Audit {split or "all"}: {count} pairs',flush=True)
    first=jobs[0]
    first_key=f'e{first["environment"]}_m{first["block"]:03d}_b{c["betas"][0]:.1f}_a{c["amplitudes"][0]:.2f}'
    previous=checkpoint(output,first_key)['payload_sha256'];one_block((str(output),c,first))
    assert checkpoint(output,first_key)['payload_sha256']==previous
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory);altered={**c,'inventory_sha256':'incompatible'}
        atomic_json(path/'experiment.json',altered)
        try:
            validate(path)
        except ValueError as exc:
            assert 'inventory' in str(exc).lower()
        else:
            raise AssertionError('Incompatible source was accepted')
    report=dict(passed=True,split=split,pairs=count,blocks=len(jobs),payload_checksums=True,
        integer_placement_and_clipping_verified=True,paired_rainfall_identical=True,
        direct_backward_reference=True,inverse_solver_used=False,native_nan_inflow=True,
        boundary_rule_enforced=True,signed_budgets=True,independent_lk_rechecks=rechecks,
        independent_filter_error=max_filter,immutable_resume=True,incompatible_source_rejected=True,
        numerical_controls=controls(),direction_controls=direction_controls(c['sources']['lk_parameters']),
        experiment_sha256=checksum(output/'experiment.json'),verification_source_sha256=checksum(__file__))
    atomic_json(output/f'verification{"_"+split if split else ""}.json',serial(report))
    return report


def checksum_bytes(array):
    from hashlib import sha256
    return sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--split',choices=['development','transfer'])
    args=parser.parse_args()
    print(json.dumps(serial(audit_centred(args.output,args.split)),indent=2))
