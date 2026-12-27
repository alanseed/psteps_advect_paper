"""Output observation, retries and a common backward E2/E5 convention."""
from datetime import datetime,timezone
import numpy as np
import pytest
import xarray as xr
from scipy.ndimage import gaussian_filter
from pysteps_param.db.core.nc_utils import write_netcdf_buffer,read_netcdf_buffer
from pysteps_param_bom_cases.event_lk import research_lk_parameters

from psteps_advect.rainfall_observation import observe,parameter_screen,attempts,ObservationQAError
from psteps_advect.corrected_pilots import transport,score


def test_observation_is_threshold_then_packing_then_transform():
    field=np.array([[-5.,-.001,0.,.1,5.,20.]])
    old=field.copy();observed=observe(field)
    np.testing.assert_array_equal(field,old)
    np.testing.assert_allclose(observed['rain_mm_h'],[[0.,0.,1.,1.,3.2,100.]])
    np.testing.assert_allclose(observed['dbr'],[[-.1,-.1,0.,0.,10*np.log10(3.2),20.]])


def test_declared_inflow_is_missing_and_unexpected_nan_is_rejected():
    field=np.array([[np.nan,0.,5.]])
    with pytest.raises(ObservationQAError,match='nonfinite'):observe(field)
    observed=observe(field,available=np.isfinite(field))
    assert np.isnan(observed['rain_mm_h'][0,0]) and np.isnan(observed['dbr'][0,0])


def test_qa_precedes_packing_and_never_clips_the_upper_limit():
    field=np.array([[10*np.log10(200.01)]])
    with pytest.raises(ObservationQAError,match='exceeds 200'):observe(field)


def test_writer_roundtrip_matches_in_memory_observation_and_masks():
    field=np.array([[np.nan,-1.,0.],[.1,5.,20.]])
    observation=observe(field,available=np.isfinite(field))
    array=xr.DataArray(observation['rain_before_packing'],dims=('y','x'),coords={'x':[0.,1000.,2000.],'y':[0.,1000.]})
    stream=write_netcdf_buffer(array,datetime(2026,12,1,tzinfo=timezone.utc))
    decoded,_=read_netcdf_buffer(stream.getvalue(),missing_as_nan=True)
    np.testing.assert_allclose(decoded.values,observation['rain_mm_h'],atol=1e-12,equal_nan=True)


def test_screen_catches_a_deterministic_failure_before_redrawing():
    p=dict(mean_db=1.6165569177858037,stdev_db=7.745929568008151,rain_fraction=.073952,beta_1=-2.,beta_2=-3.)
    result=parameter_screen(p)
    assert not result['compatible'] and result['reason']=='deterministic_upper_limit'
    assert result['upper_mm_h']==pytest.approx(359.19300539602)
    assert not parameter_screen(dict(p,stdev_db=None))['compatible']


def test_retry_is_a_bounded_whole_block_transaction():
    visited=[]
    def builder(attempt):
        visited.append(attempt)
        if attempt<2:raise ObservationQAError('synthetic QA failure')
        return dict(e2='complete',e5='complete')
    result,log=attempts(builder,3)
    assert visited==[0,1,2] and result==dict(e2='complete',e5='complete')
    assert [r['status'] for r in log]==['rejected','rejected','accepted']
    with pytest.raises(ObservationQAError,match='Exhausted'):attempts(builder,2)
    with pytest.raises(RuntimeError):attempts(lambda _: (_ for _ in ()).throw(RuntimeError('implementation failure')),3)


def test_both_experiments_detect_at_t0_and_track_to_tminus5():
    rng=np.random.default_rng(401)
    field=5.+3*gaussian_filter(rng.normal(size=(250,250)),1.)
    motion=np.broadcast_to(np.array([2/.3,-1/.3])[:,None,None],(2,250,250)).copy()
    later,backward,available=transport(field,motion)
    before=observe(field);after=observe(later,available=available)
    config=dict(lk_parameters=research_lk_parameters())
    outputs=[]
    for experiment in ['e2','e5']:
        arrays,record=score(before,after,backward,config,dict(experiment=experiment),field,later,available)
        assert record['tracking_direction']=='backward'
        assert record['relative_times_minutes']==dict(detection=0,tracking_target=-5)
        use=arrays['gaussian8_eligible'];assert use.sum()>20
        np.testing.assert_allclose(arrays['predictions'][0,use],np.broadcast_to([-2/.3,1/.3],(use.sum(),2)),atol=1e-12)
        np.testing.assert_allclose(np.median(arrays['velocity_m_s'][use],axis=0),[-2/.3,1/.3],atol=.1)
        outputs.append(arrays)
    np.testing.assert_array_equal(outputs[0]['detected_xy'],outputs[1]['detected_xy'])
    np.testing.assert_array_equal(outputs[0]['tracked_uv_pixels'],outputs[1]['tracked_uv_pixels'])
