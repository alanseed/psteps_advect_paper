import numpy as np
import pytest
from pysteps.cascade.bandpass_filters import filter_gaussian
from pysteps.cascade.decomposition import decomposition_fft
from pysteps_param import shared_utils
from psteps_advect.e5_evolution import parameters, sequence, advance, CONFIG

RAIN=dict(mean_db=3.,stdev_db=3.,rain_fraction=.08,beta_1=-2.,beta_2=-3.)


def test_temporal_coefficients_are_resolved_on_250km_and_ordered():
    fast=parameters(RAIN,218.);slow=parameters(RAIN,596.)
    assert CONFIG['n_rows']==CONFIG['n_cols']==250
    assert len(fast.lag_1)==7
    assert np.all(np.array(slow.lag_1)>=fast.lag_1)
    assert np.all(np.array(slow.lag_1)<1.)
    assert fast.mean_db==slow.mean_db==RAIN['mean_db']


def test_exactly_twelve_updates_then_one_scored_transition(monkeypatch):
    rng=np.random.default_rng(3);seed=rng.normal(4,1,(250,250))
    band=filter_gaussian((250,250),7);calls=[]
    def step(histories,flow,params,band,innovation,coordinates):
        if not calls:assert histories[0] is histories[1]
        calls.append(innovation)
        field=seed+len(calls)
        return field,decomposition_fft(field,band,compute_stats=True,normalize=True)
    monkeypatch.setattr('psteps_advect.e5_evolution.advance',step)
    flow=np.zeros((2,250,250));noise=[np.full((250,250),i) for i in range(13)]
    before,after,trace=sequence(seed,flow,parameters(RAIN,365.),noise,band,
                              shared_utils.prepare_advection_coordinates(flow,2))
    assert len(calls)==13 and [r['update'] for r in trace]==list(range(1,14))
    np.testing.assert_array_equal(before,seed+12)
    np.testing.assert_array_equal(after,seed+13)
    for actual,expected in zip(calls,noise):assert actual is expected


def test_native_seeded_update_reproducible_and_factory_restored():
    rng=np.random.default_rng(10)
    field=np.where(rng.random((250,250))<.08,rng.uniform(1,10,(250,250)),-.1)
    noise=np.roll(field,30,axis=0)
    band=filter_gaussian((250,250),7)
    history=decomposition_fft(field,band,compute_stats=True,normalize=True)
    factory=shared_utils.gen_calibrated_stoch_field
    flow=np.zeros((2,250,250));coords=shared_utils.prepare_advection_coordinates(flow,2)
    a,_=advance([history,history],flow,parameters(RAIN,365.),band,noise,coords)
    b,_=advance([history,history],flow,parameters(RAIN,365.),band,noise,coords)
    assert shared_utils.gen_calibrated_stoch_field is factory
    np.testing.assert_array_equal(a,b)
    assert np.isfinite(a).all() and a.shape==(250,250)
    assert not np.array_equal(a,field)


def test_parent_domain_rejected_before_evolution():
    with pytest.raises(ValueError,match='250-km'):
        sequence(np.zeros((1000,1000)),None,None,[],None,None)
