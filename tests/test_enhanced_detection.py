"""Contracts for detection-only enhancement and baseline-preserving unions."""
import numpy as np
from pysteps_param.advection.sparse import extract_sparse_vectors, prepare_lk_images
from pysteps_param_bom_cases.event_lk import research_lk_parameters

from psteps_advect.enhanced_detection import (combine, conditions, detect,
    detection_image, detector_specs, evaluation_grid, track)
from psteps_advect.perimeter_experiment import preprocess


def test_binary_detection_image_preserves_missing_and_threshold_semantics():
    rain=np.array([[0.,1.,2.,5.,np.nan]])
    spec=dict(kind='binary',threshold=2.)
    image=detection_image(rain,spec)
    np.testing.assert_array_equal(image[:,:4],[[0,0,0,1]])
    assert np.isnan(image[0,4])


def test_union_preserves_baseline_priority_spacing_and_origin():
    detections=dict(baseline=np.array([[10.,10.],[20.,20.]],'f4'),
                    extra=np.array([[12.,10.],[30.,30.],[15.,10.]],'f4'))
    xy,origin=combine(detections,['baseline','extra'])
    np.testing.assert_array_equal(xy,[[10,10],[20,20],[30,30],[15,10]])
    assert origin.tolist()==['baseline','baseline','extra','extra']
    capped,_=combine(detections,['baseline','extra'],maximum=2)
    np.testing.assert_array_equal(capped,detections['baseline'])
    empty,_=combine(dict(empty=np.empty((0,2))),['empty'])
    assert empty.shape==(0,2)


def test_all_conditions_use_valid_distinct_source_lists():
    specs=detector_specs();rows=conditions()
    names={s['name'] for s in specs}
    assert len(specs)==10 and len(rows)==22
    assert len({r['name'] for r in rows})==22
    for row in rows:
        assert set(row['sources'])<=names
        if len(row['sources'])>1:assert row['sources'][0]=='baseline'


def translated_pair():
    rng=np.random.default_rng(144)
    before=rng.gamma(2.,2.,size=(96,96))
    after=np.full_like(before,np.nan)
    after[:-1,2:]=before[1:,:-2]
    backward=np.zeros((2,96,96));backward[0]=-2.;backward[1]=1.
    return dict(before_mm_h=before,after_mm_h=after,backward=backward)


def test_separate_baseline_detection_tracking_matches_native_pipeline():
    data=translated_pair();settings=research_lk_parameters()
    images=np.stack([preprocess(data['before_mm_h'],1.,.1),preprocess(data['after_mm_h'],1.,.1)])
    points=detect(data['before_mm_h'],detector_specs()[0],settings)
    xy,uv,outlier=track(prepare_lk_images(images,parameters=settings),points,settings)
    native=extract_sparse_vectors(images,parameters=settings)
    np.testing.assert_array_equal(points,native.detected_xy)
    np.testing.assert_array_equal(xy,native.xy)
    np.testing.assert_array_equal(uv,native.uv)
    np.testing.assert_array_equal(outlier,native.outlier_mask)


def test_fixed_grid_uses_original_rain_and_finite_interval_truth():
    data=translated_pair()
    query,truth,clearance=evaluation_grid(data,dict(boundary_buffer_pixels=20.))
    assert len(query)>100
    assert (data['before_mm_h'][query[:,1].astype(int),query[:,0].astype(int)]>1).all()
    np.testing.assert_allclose(truth,np.broadcast_to([2/.3,-1/.3],truth.shape),atol=1e-4)
    assert (clearance>=20).all()
