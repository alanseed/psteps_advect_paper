"""Stage separation, robust targets, acceptance and checkpoint contracts."""
from copy import deepcopy
import fcntl
import json
import numpy as np
import pytest
from numpy.testing import assert_allclose
from psteps_advect.transport_inverse import (
    BINS,median_curve,jobs,job_key,seeds_for,acceptance_checks,
    generate_calibrated_motion,execute_job,run,
)
from psteps_advect.transport_reference import invert_transport


def test_median_uses_all_fields_without_being_set_by_one_failure():
    fields=np.ones((9,len(BINS)));fields[-1]*=10000
    result,counts=median_curve(fields,8)
    assert_allclose(result,1);assert (counts==9).all()
    assert fields[-1,0]==10000  # Input and failed member retained.


def test_missing_fixed_bin_cannot_be_hidden_by_median():
    values=np.ones((8,len(BINS)));values[:3,np.flatnonzero(BINS)[1]]=np.nan
    with pytest.raises(ValueError,match='Insufficient'):median_curve(values,6)
    values=np.ones((8,len(BINS)));values[:,~BINS]=np.nan
    curve,_=median_curve(values,6);assert_allclose(curve[BINS],1)


def test_calibration_validation_and_future_classification_namespaces_separate():
    c=dict(master_seed=2026112304,beta_grid=[2.2,2.6,3.],validation_betas=[2.4,2.8],calibration_members=4,validation_members=4)
    inventory=jobs(c);assert len({job_key(j) for j in inventory})==20
    cal={tuple(seeds_for(c,j)) for j in inventory if j['stage']=='calibration'}
    val={tuple(seeds_for(c,j)) for j in inventory if j['stage']=='validation'}
    assert cal.isdisjoint(val)
    assert seeds_for(c,inventory[0])==seeds_for(c,dict(stage='calibration',beta=3.4,member=0))
    future={tuple(np.random.SeedSequence([c['master_seed'],stage,member]).generate_state(2)) for stage in [2,3] for member in range(4)}
    assert (cal|val).isdisjoint(future)


def acceptance_fixture():
    return dict(engineering_smoke=False,acceptance=dict(max_observed_log_rmse=.15,max_recovery_mae=.1,max_recovery_error=.2,component_sd_ratio_bounds=[.75,1.25]))


def test_good_shape_cannot_override_smoke_or_failed_physical_spread():
    c=acceptance_fixture();fit=dict(log_rmse=.01,boundary=False,flat_forward_response=False);r=[dict(error=.01)]
    assert all(acceptance_checks(c,fit,r,np.ones(2)).values())
    c['engineering_smoke']=True;assert not all(acceptance_checks(c,fit,r,np.ones(2)).values())
    c['engineering_smoke']=False;assert not acceptance_checks(c,fit,r,np.array([.5,1.]))['physical_spread']
    assert not acceptance_checks(c,dict(fit,boundary=True),r,np.ones(2))['interior']


def test_candidate_generator_is_rejected_before_generation():
    with pytest.raises(ValueError,match='candidate'):
        generate_calibrated_motion(dict(status='candidate_only'),19)


def test_broken_published_checkpoint_is_not_regenerated(tmp_path):
    job=dict(stage='calibration',beta=2.2,member=0);p=tmp_path/'trials';p.mkdir()
    (p/(job_key(job)+'.json')).write_text(json.dumps(dict(job=job,sha256='broken')))
    with pytest.raises(ValueError,match='Invalid checkpoint'):execute_job((str(tmp_path),{},job))


def test_duplicate_coordinator_rejected_without_status_mutation(tmp_path):
    with (tmp_path/'.coordinator.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        with pytest.raises(ValueError,match='Another coordinator'):run(tmp_path)
    assert not (tmp_path/'status.json').exists()


def test_transport_reference_extension_reaches_same_fixed_tolerance():
    backward=np.zeros((2,64,64));backward[0]=-.95*np.indices((64,64))[1]
    delta,audit=invert_transport(backward,np.array([[1.,3.]]))
    assert audit['extended_points']==1 and audit['max_residual_pixels']<1e-4
    assert_allclose(np.array([1.,3.])+delta[0],[20.,3.],atol=.002)
    with pytest.raises(ValueError,match='did not converge'):
        invert_transport(backward,np.array([[1.,3.]]),additional_iterations=0)


def test_compatible_model_family_keeps_nonmonotonic_gaps():
    from psteps_advect.transport_inverse import compatible_intervals
    grid=np.array([2.,2.2,2.4,2.6,2.8,3.])
    assert compatible_intervals(grid,[True,True,False,False,True,True])==[[2.,2.2],[2.8,3.]]
