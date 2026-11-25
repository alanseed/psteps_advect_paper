"""Paired curve attribution must retain cross terms and common scales."""
import numpy as np
from numpy.testing import assert_allclose
from scipy.spatial.distance import pdist
from psteps_advect.lk_sampling_attribution import sparse_curves,curve_error_decomposition
from psteps_advect.spatial_structure import EDGES


def test_common_scale_increment_identity_and_direct_pairs():
    rng=np.random.default_rng(9304);xy=rng.uniform(0,250,(90,2))
    truth=rng.normal(size=(90,2));estimate=(truth+.4*truth+rng.normal(0,.3,truth.shape)).astype('f4')
    scales=np.array([2.,3.]);curves,own,counts=sparse_curves(xy,truth,estimate,scales)
    assert_allclose(curves[1]-curves[0],curves[2]+curves[3],atol=1e-13,equal_nan=True)
    distances=pdist(xy)
    for c in range(2):
        total=np.histogram(distances,EDGES,weights=pdist(truth[:,c,None])**2)[0]
        expected=np.divide(total,counts,out=np.full(len(counts),np.nan),where=counts>=30)/scales[c]**2
        assert_allclose(curves[0,c],expected,atol=1e-13,equal_nan=True)
        assert_allclose(own[0,c],expected*scales[c]**2/truth[:,c].var(),equal_nan=True)


def test_curve_mse_decomposition_includes_signed_cross_term():
    dense=np.array([1.,2.,3.]);sampled=np.array([2.,1.,4.]);lk=np.array([1.5,3.,5.])
    terms=curve_error_decomposition(dense,sampled,lk)
    assert_allclose(terms[:3].sum(0),terms[3]);assert terms[2,0]<0


def test_empty_support_remains_missing():
    c,own,count=sparse_curves(np.empty((0,2)),np.empty((0,2)),np.empty((0,2)),np.ones(2))
    assert np.isnan(c).all() and np.isnan(own).all() and not count.any()


def test_correlated_sampling_can_reduce_total_curve_variance():
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location('sampling_uncertainty',Path(__file__).parents[1]/'scripts/summarise_lk_sampling_uncertainty.py')
    module=module_from_spec(spec);spec.loader.exec_module(module)
    dense=np.linspace(.5,1.5,32);sampled=.5*dense+.5;lk=sampled+.1*np.sin(np.arange(32))
    result=module.paired_variance(np.stack([dense,sampled,lk],axis=1)[:,:,None])
    assert result['max_variance_identity_error']<1e-13
    assert result['observed_sd_D_T_L'][1,0]<result['observed_sd_D_T_L'][0,0]
    assert result['covariance_D_A_B'][0,0,1]<0


def test_reference_extension_preserves_converged_original_results():
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    from psteps_advect.synthetic_lk import forward_displacement
    spec=spec_from_file_location('reference_extension',Path(__file__).parents[1]/'scripts/repair_lk_sampling_references.py')
    module=module_from_spec(spec);spec.loader.exec_module(module)
    backward=np.zeros((2,12,12));backward[0]=-.7;backward[1]=.3
    xy=np.array([[3.,4.],[5.,6.]])
    expected=forward_displacement(backward,xy);actual=module.extended_displacement(backward,xy)
    assert_allclose(actual[0],expected[0],atol=0,rtol=0);assert_allclose(actual[1],expected[1],atol=0,rtol=0)


def test_reference_extension_converges_slow_contracting_map():
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    from psteps_advect.synthetic_lk import forward_displacement
    spec=spec_from_file_location('slow_reference_extension',Path(__file__).parents[1]/'scripts/repair_lk_sampling_references.py')
    module=module_from_spec(spec);spec.loader.exec_module(module)
    backward=np.zeros((2,64,64));backward[0]=-.95*np.indices((64,64))[1]
    xy=np.array([[1.,3.]])
    _,original_residual=forward_displacement(backward,xy)
    assert original_residual[0]>=1e-4
    displacement,residual=module.extended_displacement(backward,xy)
    assert residual[0]<1e-4
    assert_allclose(xy[0]+displacement[0],[20.,3.],atol=.002)
