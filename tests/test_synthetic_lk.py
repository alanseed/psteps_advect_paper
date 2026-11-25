"""Independent checks of transport truth and spatial estimators."""
from types import SimpleNamespace
from psteps_advect.spatial_structure import FINE_BIN
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from psteps_advect.synthetic_lk import (
    forward_displacement, common_indices, structure, dense_structure,
)


def test_forward_map_recovers_translation_and_shear():
    yy,xx=np.indices((60,60));xy=np.array([[15.,20.],[30.,25.],[40.,35.]])
    backward=np.stack([-2-.05*yy,np.full_like(xx,-1.,dtype=float)])
    uv,residual=forward_displacement(backward,xy)
    assert_allclose(uv[:,1],1,atol=1e-4)
    assert_allclose(uv[:,0],2+.05*(xy[:,1]+1),atol=1e-4)
    assert np.max(residual)<1e-4


def test_common_coordinates_follow_identity_not_input_order():
    a=SimpleNamespace(xy=np.array([[3,4],[1,2],[8,9]]))
    b=SimpleNamespace(xy=np.array([[1,2],[7,8],[3,4]]))
    ia,ib=common_indices([a,b])
    assert_array_equal(a.xy[ia],b.xy[ib]);assert_array_equal(a.xy[ia],[[1,2],[3,4]])


def test_fft_dense_estimator_matches_enumerated_grid_pairs():
    rng=np.random.default_rng(3491);field=rng.normal(size=(2,12,13))
    yy,xx=np.indices(field.shape[1:]);xy=np.column_stack([xx.ravel(),yy.ravel()])
    direct,count,weights=structure(xy,field.reshape(2,-1).T)
    with np.errstate(invalid="ignore", divide="ignore"):
        fft,fftcount,fftweights=dense_structure(field)
    ok=count>=30
    assert_allclose(fft[ok],direct[ok],atol=1e-12)
    assert_allclose(fftcount,2*count)
    assert_allclose(fftweights[ok[FINE_BIN]],weights[ok[FINE_BIN]],atol=1e-12)


def test_structure_standardisation_invariant_to_component_offsets_and_scales():
    rng=np.random.default_rng(926);xy=rng.uniform(0,250,(80,2));uv=rng.normal(size=(80,2))
    a,_,_=structure(xy,uv);b,_,_=structure(xy,uv*[3,8]+[-9,5])
    assert_allclose(a,b,equal_nan=True)


def test_sparse_empty_support_is_missing():
    y,count,w=structure(np.empty((0,2)),np.empty((0,2)))
    assert np.isnan(y).all();assert not count.any();assert not w.any()
