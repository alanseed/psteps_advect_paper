"""Paired E2 rainfall placement diagnostic, separate from the main matrix."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

import cv2
import numpy as np
from pysteps import extrapolation
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param.rain_stats_compute import power_spectrum_1D

from .cases_io import atomic_json
from .e2_backward import measure, publish
from .e2_experiment import checkpoint
from .e2_numerics import smooth
from .e2_sources import checksum, serial, software


def centre_rain(before):
    """Integer-translate wet-area centroid to domain centre; fill with dry -0.1 dBR.

    This is zero rainfall, not numeric zero dBR (which denotes 1 mm/h).
    Translation is chosen from the initial rainfall alone; nothing wraps.
    """
    before=np.asarray(before,float)
    if before.ndim!=2 or not np.isfinite(before).all():
        raise ValueError('A finite two-dimensional rainfall field is required')
    wet=before>0
    if not wet.any():
        raise ValueError('Cannot centre a field without wet pixels')
    ny,nx=before.shape
    centroid=np.argwhere(wet).mean(axis=0)
    shift=np.rint((np.array(before.shape)-1)/2-centroid).astype(int)
    dy,dx=map(int,shift)
    target=np.full_like(before,-.1)
    y0,y1=max(0,-dy),min(ny,ny-dy)
    x0,x1=max(0,-dx),min(nx,nx-dx)
    if y1>y0 and x1>x0:
        target[y0+dy:y1+dy,x0+dx:x1+dx]=before[y0:y1,x0:x1]
    after_wet=target>0
    original_mass=np.where(wet,10**(before/10),0.).sum()
    retained_mass=np.where(after_wet,10**(target/10),0.).sum()
    metadata=dict(shift_xy_pixels=[dx,dy],original_wet_centroid_xy=centroid[::-1],
        centred_wet_centroid_xy=np.argwhere(after_wet).mean(axis=0)[::-1],
        rain_fraction_before=float(wet.mean()),rain_fraction_centred=float(after_wet.mean()),
        wet_pixels_clipped=int(wet.sum()-after_wet.sum()),
        rainfall_mass_fraction_clipped=float(1-retained_mass/original_mass),
        filling='zero mm/h represented by -0.1 dBR; no wrap',
        selection='rounded integer shift from wet-area centroid to domain centre; no LK outcome used')
    return target,serial(metadata)


def descriptors(before):
    wet=before[before>0]
    _,fit=power_spectrum_1D(before,15.)
    return dict(rain_fraction=float((before>0).mean()),wet_mean_dbr=float(wet.mean()),
                wet_sd_dbr=float(wet.std()),beta_1=fit['beta_1'],beta_2=fit['beta_2'])


def run(parent,output):
    parent,output=Path(parent).resolve(),Path(output).resolve()
    if output.exists():
        raise ValueError('Use a new placement diagnostic archive')
    c=json.loads((parent/'experiment.json').read_text())
    verified=json.loads((parent/'verification.json').read_text())
    if not verified['passed']:
        raise ValueError('A verified parent pilot is required')
    current=software()
    if c['software']!=current:
        raise ValueError('Parent software changed; freeze an explicit new comparison first')
    selected=[s for s in c['inputs'] if s['job']['environment']==2]
    if len(selected)!=24:
        raise ValueError('Expected four rainfall blocks and all six motion conditions')
    inputs=[]
    for source in selected:
        path=parent/'pairs'/f'{source["key"]}.npz'
        record=json.loads(path.with_suffix('.json').read_text())
        if checksum(path)!=record['payload_sha256']:
            raise ValueError('Parent payload changed')
        inputs.append(dict(key=source['key'],path=str(path),sha256=checksum(path),
                           record_sha256=checksum(path.with_suffix('.json'))))
    output.mkdir(parents=True)
    manifest=dict(kind='supplementary_paired_rainfall_placement',time_zone='UTC',
        started_utc=datetime.now(timezone.utc).isoformat(),parent=str(parent),
        parent_manifest_sha256=checksum(parent/'experiment.json'),
        parent_verification_sha256=checksum(parent/'verification.json'),inputs=inputs,
        software=current,diagnostic_source_sha256=checksum(__file__),
        shift_rule='integer wet-area centroid shift, independently for each of the four initial rainfall blocks',
        placement_inflow='zero rainfall (-0.1 dBR); no wrap; clipped rainfall measured',
        transport_inflow='native NaN, unchanged from parent',
        motion='parent Eulerian velocity field unchanged in grid coordinates; native transport recalculated',
        independence='24 paired conditions, four rainfall/motion blocks; not additional independent replicates',
        boundary_rule=c['boundary_rule'],widths=c['widths'],lk_parameters=c['sources']['lk_parameters'])
    atomic_json(output/'experiment.json',serial(manifest))
    shutil.copyfile(__file__,output/'frozen_placement.py')
    shutil.copyfile(parent/'frozen_protocol.md',output/'parent_frozen_protocol.md')
    cv2.setNumThreads(1)
    records=[];placements={}
    for source in inputs:
        path=Path(source['path']);old=json.loads(path.with_suffix('.json').read_text())
        with np.load(path) as z:
            before,placement=centre_rain(z['before_dbr'])
            motion=z['prescribed_velocity'].copy()
            images,backward=extrapolation.get_method('semilagrangian')(
                before,motion*.3,1,outval=np.nan,return_displacement=True,
                n_iter=1,interp_order=1,map_coordinates_mode='constant')
            # The renderer map depends on motion alone, which remains fixed.
            assert np.array_equal(backward,z['backward_displacement'],equal_nan=True)
            after=images[0]
            arrays,record=measure(before,after,backward,c['sources']['lk_parameters'])
            block=old['job']['block']
            if block in placements:
                assert placement==placements[block]
            placements[block]=placement
            old_support=smooth(z['interval_velocity'],12.)[1]
            new_support=smooth(arrays['interval_velocity'],12.)[1]
            old_wet=(z['after_dbr']>0)&np.isfinite(z['after_dbr'])
            new_wet=(after>0)&np.isfinite(after)
            record.update(key=source['key'],job=old['job'],beta=old['beta'],amplitude=old['amplitude'],
                rainfall=descriptors(before),placement=placement,
                original_counts=old['counts'],original_rainfall=old['rainfall'],
                original_gaussian8_budget=old.get('gaussian8_budget'),
                original_gaussian8_only_budget=old.get('gaussian8_only_budget'),
                wet_fraction_inside_gaussian12_support=dict(
                    original=float((old_wet&old_support).sum()/old_wet.sum()),
                    centred=float((new_wet&new_support).sum()/new_wet.sum())),
                parent_payload_sha256=source['sha256'])
            arrays.update(before_dbr=before,after_dbr=after,backward_displacement=backward,
                          prescribed_velocity=motion)
            records.append(publish(output,source['key'],arrays,record))
    # Read back all payloads; independently reproduce translation and rendering.
    from scipy.ndimage import map_coordinates
    rechecks=[]
    for i,source in enumerate(inputs):
        assert checksum(source['path'])==source['sha256']
        assert checksum(Path(source['path']).with_suffix('.json'))==source['record_sha256']
        checkpoint(output,source['key'])
        with np.load(source['path']) as old,np.load(output/'pairs'/f'{source["key"]}.npz') as new:
            dx,dy=records[i]['placement']['shift_xy_pixels']
            yy,xx=np.indices(old['before_dbr'].shape)
            expected=map_coordinates(old['before_dbr'],[yy-dy,xx-dx],order=0,
                                      mode='constant',cval=-.1,prefilter=False)
            np.testing.assert_array_equal(new['before_dbr'],expected)
            np.testing.assert_array_equal(new['prescribed_velocity'],old['prescribed_velocity'])
            np.testing.assert_array_equal(new['backward_displacement'],old['backward_displacement'])
            source_grid=np.stack([xx,yy])+new['backward_displacement']
            expected_after=map_coordinates(expected,[source_grid[1],source_grid[0]],order=1,
                                            mode='constant',cval=np.nan,prefilter=False)
            np.testing.assert_allclose(new['after_dbr'],expected_after,atol=1e-10,equal_nan=True)
            assert np.all(new['boundary_valid'][new['eligible']])
            if i in [0,6,12,18]:
                fresh=extract_sparse_vectors(np.stack([new['after_dbr'],new['before_dbr']]),
                                             parameters=c['sources']['lk_parameters'])
                for name,actual in [('detected_xy',fresh.detected_xy),('xy',fresh.xy),
                                    ('tracked_uv_pixels',fresh.uv),('outlier_mask',fresh.outlier_mask)]:
                    np.testing.assert_array_equal(new[name],actual)
                rechecks.append(source['key'])
    assert software()==current and checksum(__file__)==manifest['diagnostic_source_sha256']
    assert checksum(parent/'experiment.json')==manifest['parent_manifest_sha256']
    assert checksum(parent/'verification.json')==manifest['parent_verification_sha256']
    verification=dict(passed=True,pairs=24,independent_lk_rechecks=rechecks,
        integer_translation_independently_verified=True,unchanged_motion_and_maps=True,
        native_transport_independently_reconstructed=True,parent_unchanged=True)
    atomic_json(output/'verification.json',verification)
    report=dict(complete=True,pairs=24,independent_blocks=4,placements=placements,
        original_common_scorable=sum(r['original_counts']['common_eligible']>=20 for r in records),
        centred_common_scorable=sum(r['counts']['common_eligible']>=20 for r in records),
        original_h8_scorable=sum(r['original_counts']['gaussian8_eligible']>=20 for r in records),
        centred_h8_scorable=sum(r['counts']['gaussian8_eligible']>=20 for r in records),
        by_block=[dict(block=b,
            original_common=[r['original_counts']['common_eligible'] for r in records if r['job']['block']==b],
            centred_common=[r['counts']['common_eligible'] for r in records if r['job']['block']==b],
            centred_h8=[r['counts']['gaussian8_eligible'] for r in records if r['job']['block']==b]) for b in range(4)],
        verification_sha256=checksum(output/'verification.json'),completed_utc=datetime.now(timezone.utc).isoformat(),
        interpretation='Supplementary placement diagnostic only. Rain/motion co-location changes; clipping and spectral changes recorded. Paired count improvement is not independent evidence of improved Gaussian8 response. No main gate is altered.')
    atomic_json(output/'placement_report.json',serial(report))
    print(json.dumps(serial(report),indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();run(args.parent,args.output)


if __name__=='__main__':
    main()
