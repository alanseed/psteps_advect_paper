import numpy as np
import pytest
from psteps_advect.e2_placement import centre_rain


def test_centred_integer_translation_preserves_rain_and_fills_dry_without_wrap():
    field=np.full((21,21),-.1);field[2:5,3:6]=10.
    centred,meta=centre_rain(field)
    assert meta['shift_xy_pixels']==[6,7]
    np.testing.assert_allclose(meta['centred_wet_centroid_xy'],[10,10])
    assert meta['wet_pixels_clipped']==0
    np.testing.assert_array_equal(centred[9:12,9:12],np.full((3,3),10.))
    assert (centred>0).sum()==9
    assert (centred[:7]==-.1).all()
    assert meta['rainfall_mass_fraction_clipped']==0


def test_centred_translation_accounts_for_clipped_secondary_rain():
    field=np.full((21,21),-.1);field[1:4,1:4]=10.;field[-1,-1]=20.
    centred,meta=centre_rain(field)
    assert meta['wet_pixels_clipped']==1
    np.testing.assert_allclose(meta['rainfall_mass_fraction_clipped'],100/190)
    assert centred.max()==10.


@pytest.mark.parametrize('means,reference,amplitudes', [
    ([2.,-1.],[2.,2.],[.75,1.5]),
    ([-.1,1.7],[1.1,1.1],[.7/1.1,1.,1.9/1.1]),
])
def test_main_block_centres_before_transport_and_retains_pairing(tmp_path,monkeypatch,means,reference,amplitudes):
    from types import SimpleNamespace
    import json
    from psteps_advect.e2_experiment import one_block
    from pysteps_param_bom_cases.event_lk import research_lk_parameters
    from psteps_advect.e2_numerics import power_law_motion
    rng=np.random.default_rng(810)
    raw=np.full((250,250),-.1)
    raw[160:210,20:70]=rng.uniform(1,10,(50,50))
    calls=[]
    def generator(*args,**kwargs):
        calls.append(1)
        return SimpleNamespace(field=raw.copy(),distance=0.,attempts=1,tolerance_achieved=True)
    monkeypatch.setattr('psteps_advect.e2_experiment.gen_calibrated_stoch_field',generator)
    e=dict(environment=2,rain_parameters=dict(mean_db=2.,stdev_db=4.,rain_fraction=.1,beta_1=-2.,beta_2=-3.),scale_break_km=15.)
    c=dict(tracking_direction='backward',sources=dict(environments=[e],lk_parameters=research_lk_parameters(),
        mean_velocity_m_s=means,sd_reference_m_s=reference),betas=[2.7],amplitudes=amplitudes,pixel_metres=1000.,interval_seconds=300.)
    job=dict(environment=2,block=0,rain_seed=[11,12],motion_seed=[13,14])
    rows=one_block((str(tmp_path),c,job))
    assert len(calls)==1 and len(rows)==len(amplitudes)
    expected,placement=centre_rain(raw)
    for amp,row in zip(c['amplitudes'],rows):
        assert row['placement']==placement
        with np.load(tmp_path/'pairs'/f'{row["key"]}.npz') as z:
            np.testing.assert_array_equal(z['before_dbr'],expected)
            np.testing.assert_array_equal(z['raw_generator_dbr'],raw)
            np.testing.assert_allclose(z['prescribed_velocity'],power_law_motion(2.7,means,np.array(reference)*amp,[13,14]))
            np.testing.assert_allclose(z['prescribed_velocity'].mean(axis=(1,2)),means,atol=1e-12)
            np.testing.assert_allclose(z['prescribed_velocity'].std(axis=(1,2)),np.array(reference)*amp,atol=1e-12)
            assert z['predictions'].shape[0]==7
            assert z['boundary_valid'][z['eligible']].all()
    one_block((str(tmp_path),c,job))
    assert len(calls)==1  # A completed block resumes without regeneration.
