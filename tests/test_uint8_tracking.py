"""Control quantisation, native equivalence, and truthful error accounting."""
import numpy as np
from scipy.ndimage import shift
from pysteps.tracking.lucaskanade import track_features

from psteps_advect.uint8_tracking import encode_pair,track_uint8
from psteps_advect.rescaling_pilot import error_metrics


def test_fixed_mapping_clips_instead_of_unsigned_wrapping():
    image=np.ma.masked_invalid(np.array([[-30.,-25.,10.,20.,35.,np.nan]]))
    encoded,diagnostics=encode_pair([image,image],'fixed_20')
    np.testing.assert_array_equal(encoded[0][0,[0,1,3,4]],[0,0,255,255])
    assert encoded[0].dtype==np.uint8
    assert diagnostics[0]['below_fraction']==.2
    assert diagnostics[0]['above_fraction']==.2
    assert diagnostics[0]['valid_pixels']==5


def test_shared_mapping_preserves_same_intensity_across_frames():
    first=np.array([[0.,5.,10.]])
    second=np.array([[0.,5.,20.]])
    independent,_=encode_pair([first,second],'independent')
    shared,_=encode_pair([first,second],'shared_pair')
    assert independent[0][0,1]!=independent[1][0,1]
    assert shared[0][0,1]==shared[1][0,1]
    assert independent[0][0,1]==127 # native truncation, not rounding


def test_baseline_adapter_matches_native_on_masked_subpixel_translation():
    rng=np.random.default_rng(799)
    first=rng.normal(5,2,(100,100))
    second=shift(first,(.7,1.3),order=1,mode='constant',cval=np.nan,prefilter=False)
    first=np.ma.masked_invalid(first);second=np.ma.masked_invalid(second)
    xy=np.array([[30.,30.],[50.,50.],[70.,70.]],dtype='f4')
    settings=dict(winsize=[31,31],nr_levels=3,min_eig_thr=3e-5)
    images,_=encode_pair([first,second],'independent')
    uv,success,err=track_uint8(images,xy,settings)
    native_xy,native_uv=track_features(first,second,xy,**settings)
    np.testing.assert_array_equal(native_xy,xy[success])
    np.testing.assert_array_equal(native_uv,uv[success])
    assert np.isfinite(err[success]).all()


def test_empty_and_failed_tracks_have_no_zero_error_payload():
    images=[np.zeros((80,80),'u1')]*2
    uv,success,error=track_uint8(images,np.empty((0,2)),{})
    assert uv.shape==(0,2) and len(success)==0
    uv,success,error=track_uint8(images,np.array([[40.,40.]],'f4'),{})
    assert not success.any() and np.isnan(uv).all() and np.isnan(error).all()


def test_bias_variance_and_tail_counts_are_separate():
    error=np.array([[3.,4.],[3.,-4.]])
    m=error_metrics(error)
    np.testing.assert_array_equal(m['bias_m_s'],[3.,0.])
    np.testing.assert_array_equal(m['variance_m2_s2'],[0.,16.])
    assert m['vector_mse']==25. and m['vector_rmse']==5.
    assert m['exceed_counts']==[2,0,0] # strict >2, >5, >10 m/s
    assert error_metrics(np.empty((0,2)))['vector_mse'] is None


def test_constant_image_mapping_has_defined_zero_range_behaviour():
    images,diagnostics=encode_pair([np.ones((10,10))*4.]*2,'independent')
    assert not images[0].any() and diagnostics[0]['gain_codes_per_dbr'] is None
