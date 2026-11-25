"""Censoring, applicability and independent validation contracts."""
import numpy as np
import pytest
from numpy.testing import assert_allclose
from psteps_advect.affine_inverse import fit_affine, apply_affine, inventory
from psteps_advect.transport_inverse import seeds_for


def test_censored_anchor_cannot_change_affine_fit():
    records=[dict(input_beta=2.3,recovered_beta=2.2,boundary=True),
             dict(input_beta=2.7,recovered_beta=2.4,boundary=False),
             dict(input_beta=3.1,recovered_beta=2.7,boundary=False)]
    m=fit_affine(records)
    assert_allclose([m['intercept'],m['slope']],[-.5,4/3])
    records[0]['input_beta']=100
    assert fit_affine(records)['slope']==m['slope']
    assert m['residual_degrees_of_freedom']==0
    assert_allclose(apply_affine(m,2.55),2.9)
    assert apply_affine(m,2.2) is None
    assert apply_affine(m,2.55,boundary=True) is None
    assert apply_affine(m,np.nan) is None


def test_unidentified_or_reversed_response_rejected():
    with pytest.raises(ValueError,match='two distinct'):
        fit_affine([dict(input_beta=2.7,recovered_beta=2.4,boundary=False)])
    with pytest.raises(ValueError,match='Nonpositive'):
        fit_affine([dict(input_beta=2.7,recovered_beta=2.7,boundary=False),
                    dict(input_beta=3.1,recovered_beta=2.4,boundary=False)])


def test_new_seed_blocks_are_disjoint_and_paired_across_beta():
    c=dict(master_seed=2026112305,validation_betas=[2.3,2.7,3.1],validation_members=32)
    jobs=inventory(c); new={tuple(seeds_for(c,j)) for j in jobs}
    old={tuple(seeds_for(dict(master_seed=2026112304),dict(stage=s,member=m)))
         for s in ['calibration','validation'] for m in range(32)}
    assert len(jobs)==96 and len(new)==32 and new.isdisjoint(old)


def test_failed_support_retains_exploratory_result_without_passing_validation():
    from psteps_advect.affine_inverse import recover_condition
    from psteps_advect.lk_inverse import BINS
    grid=np.array([2.,3.]); forward=np.array([np.ones(len(BINS)),np.ones(len(BINS))*2])
    records=[dict(input_beta=2.,recovered_beta=2.,boundary=False),
             dict(input_beta=3.,recovered_beta=3.,boundary=False)]
    model=fit_affine(records)
    members=[dict(lk=np.ones(len(BINS))*np.sqrt(2)) for _ in range(4)]
    members[-1]['lk'][np.flatnonzero(BINS)[3]]=np.nan
    result=recover_condition(2.5,members,grid,forward,model,4)
    assert not result['validation_supported']
    assert result['evidence_status']=='exploratory_insufficient_support'
    assert_allclose(result['corrected_beta'],2.5)
    assert result['eligible_members'][np.flatnonzero(BINS)[3]]==3
