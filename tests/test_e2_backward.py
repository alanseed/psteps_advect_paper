import numpy as np
import pytest

from psteps_advect.e2_backward import backward_truth, measure, direction_controls
from pysteps_param_bom_cases.event_lk import research_lk_parameters


def test_direct_backward_reference_sign_units_and_source_mask():
    before=np.ones((20,20));back=np.broadcast_to(np.array([-2.,1.])[:,None,None],(2,20,20)).copy()
    yy,xx=np.indices(before.shape);expected=(xx>=2)&(yy<19)
    after=np.where(expected,1.,np.nan)
    truth,valid,source=backward_truth(before,after,back)
    assert np.array_equal(valid,expected)
    np.testing.assert_allclose(truth[:,valid],np.broadcast_to(np.array([-2.,1.])[:,None]/.3,truth[:,valid].shape))
    assert np.isnan(truth[:,~valid]).all()
    np.testing.assert_array_equal(source,np.stack([xx,yy])+back)


def test_folded_map_still_has_direct_destination_reference():
    before=np.ones((20,20));yy,xx=np.indices(before.shape)
    # source_x=10+3*sin(x) is nonmonotonic: several destinations can share it.
    back=np.stack([10+3*np.sin(xx)-xx,np.zeros_like(xx)]).astype(float)
    truth,valid,_=backward_truth(before,before,back)
    assert valid.all()
    np.testing.assert_allclose(truth,back/.3)


def test_backward_measure_recalculates_all_lk_stages(monkeypatch):
    from pysteps_param.advection._sparse_lk import SparseVectors
    observed=[];points=np.array([[80.,80.],[100.,100.],[120.,120.]])
    before=np.ones((250,250));after=np.full((250,250),2.)
    back=np.broadcast_to(np.array([-1.,0.])[:,None,None],(2,250,250)).copy();after[:,0]=np.nan
    def extract(images,parameters):
        observed.append(images.copy())
        return SparseVectors(points.copy(),points.copy(),np.tile([-1.,0.],(3,1)),np.array([False,True,False]))
    monkeypatch.setattr('psteps_advect.e2_backward.extract_sparse_vectors',extract)
    arrays,record=measure(before,after,back,research_lk_parameters())
    assert len(observed)==1
    np.testing.assert_array_equal(observed[0][0],after)
    np.testing.assert_array_equal(observed[0][1],before)
    np.testing.assert_array_equal(arrays['outlier_mask'],[False,True,False])
    assert not arrays['eligible'][1]
    np.testing.assert_allclose(arrays['velocity_m_s'][:,0],-1/.3)
    assert record['inverse_solver_used'] is False
    assert 'inverse_residual_pixels' not in arrays


def test_native_reverse_lk_controls():
    result=direction_controls(research_lk_parameters())
    assert result['passed']
    assert len(result['controls'])==5
    assert result['maximum_lk_rmse_pixels']<.05


def test_invalid_physical_interval_rejected():
    with pytest.raises(ValueError,match='interval'):
        backward_truth(np.ones((4,4)),np.ones((4,4)),np.zeros((2,4,4)),seconds=0)


def test_fractional_endpoint_clearance_edges_nan_and_threshold():
    from psteps_advect.e2_backward import endpoint_clearance
    valid=np.ones((60,60),bool);valid[30,30]=False
    points=np.array([[10.,15.],[9.99,15.],[40.,30.],[39.99,30.],[36.,38.]])
    distance=endpoint_clearance(valid,points)
    np.testing.assert_allclose(distance,[10.,9.99,10.,9.99,10.],atol=1e-12)
    np.testing.assert_array_equal(distance>=10.,[True,False,True,False,True])
