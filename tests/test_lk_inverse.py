"""The inverse objective and independent validation protocol have explicit contracts."""
from copy import deepcopy
import numpy as np
import pytest
from numpy.testing import assert_allclose
from psteps_advect.lk_inverse import (
    BINS, conditional_loss, fit_curve, ensemble_mean, jobs, job_key, encode_report,
)
from psteps_advect.spatial_structure import EDGES


def family(betas):
    h=(EDGES[:-1]+EDGES[1:])/2
    return np.array([(h/30)**(beta-2) for beta in betas])


def test_off_grid_power_law_recovered_exactly_by_log_interpolation():
    beta=np.array([2.2,2.6,3.,3.4]);target=family([2.85])[0]
    result=fit_curve(beta,family(beta),target)
    assert result['beta']==pytest.approx(2.85)
    assert result['loss']<1e-24
    assert not result['boundary']


def test_objective_does_not_remove_amplitude_discrepancy():
    target=family([2.7])[0]
    assert conditional_loss(target*2,target)==pytest.approx(np.log(2)**2)


def test_bad_fixed_bins_are_errors_not_dropped_from_objective():
    target=family([2.7])[0];bad=target.copy();bad[np.flatnonzero(BINS)[0]]=np.nan
    with pytest.raises(ValueError,match='Every objective bin'):conditional_loss(bad,target)
    bad=target.copy();bad[np.flatnonzero(BINS)[1]]=0
    with pytest.raises(ValueError):conditional_loss(bad,target)
    bad=target.copy();bad[~BINS]=np.nan
    assert conditional_loss(bad,target)==0


def test_nonmonotonic_forward_response_checks_every_bracket():
    curves=family([2.2,3.2,2.5,3.5]);grid=[2.,2.5,3.,3.5]
    result=fit_curve(grid,curves,family([3.4])[0])
    assert result['beta']==pytest.approx(3.45)
    assert result['loss']<1e-24


def test_flat_forward_response_is_reported_as_unidentified():
    curves=family([2.7,2.7,2.7])
    result=fit_curve([2.2,2.8,3.4],curves,curves[0])
    assert result['flat_forward_response']


def test_extrapolation_is_not_permitted():
    result=fit_curve([2.2,2.8,3.4],family([2.2,2.8,3.4]),family([3.8])[0])
    assert result['beta']==3.4 and result['boundary']


def test_members_are_averaged_before_log_discrepancy():
    values=family([2.6,2.8]);mean,count=ensemble_mean(values,2)
    assert_allclose(mean,values.mean(0));assert (count==2).all()
    values[0,np.flatnonzero(BINS)[0]]=np.nan
    with pytest.raises(ValueError,match='Insufficient'):ensemble_mean(values,2)


def test_job_inventory_keeps_training_and_off_grid_validation_separate():
    c=dict(beta_grid=[2.2,2.8,3.4],validation_betas=[2.5,3.1],calibration_members=2,
           validation_members=3,chi30_targets={'lower':.065,'upper':.199})
    inventory=jobs(c)
    assert len(inventory)==24
    assert len({job_key(j) for j in inventory})==len(inventory)
    assert {j['beta'] for j in inventory if j['stage']=='validation'}.isdisjoint(c['beta_grid'])


def test_native_metadata_datetime_and_missing_numbers_round_trip():
    import datetime as dt
    import json
    when=dt.datetime(2025,4,29,18,25,tzinfo=dt.UTC)
    result=json.loads(encode_report(dict(valid_time=when,missing=np.nan,values=np.array([1.,2.]))))
    assert result['valid_time']=='2025-04-29 18:25:00+00:00'
    assert result['missing'] is None
    assert result['values']==[1.,2.]


def test_duplicate_coordinator_is_rejected_before_touching_archive(tmp_path):
    import fcntl
    from psteps_advect.lk_inverse import run
    with (tmp_path/'.coordinator.lock').open('a+') as owner:
        fcntl.flock(owner.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        with pytest.raises(ValueError,match='Another coordinator'):
            run(tmp_path)
    assert not (tmp_path/'status.json').exists()
