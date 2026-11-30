"""Independent OK controls for the detector reanalysis."""
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path

import numpy as np

spec=spec_from_file_location('kriging_reanalysis',Path(__file__).resolve().parents[1]/'scripts/analyse_detection_kriging.py')
analysis=module_from_spec(spec);spec.loader.exec_module(analysis)


def test_independent_augmented_and_production_ok_match_for_both_components():
    xy=np.array([[2.,3.],[8.,4.],[5.,11.],[15.,18.],[25.,9.]])
    values=np.array([[1.,-2.],[4.,-1.],[3.,2.],[2.,6.],[-1.,3.]])
    query=np.array([[3.,4.],[10.,9.],[20.,14.]])
    settings=dict(smoothness=.23,scale_km=120.,nugget_to_sill_ratio=.7722155247954949,
                  diagonal_jitter=1e-8,lookup_step_km=None,lookup_max_distance_km=600.)
    actual=analysis.model_predictions(xy,values,query,settings)
    expected=analysis.independent_ok(xy,values,query,settings)
    np.testing.assert_allclose(actual,expected,atol=1e-12,rtol=1e-12)


def test_unknown_constant_mean_preserves_constant_components_with_nugget():
    xy=np.array([[0.,0.],[5.,10.],[20.,10.]])
    query=np.array([[10.,5.],[30.,30.],[-2.,8.]])
    values=np.broadcast_to([6.,-4.],(len(xy),2))
    settings=dict(smoothness=.88,scale_km=39.,nugget_to_sill_ratio=.8,
                  diagonal_jitter=1e-8,lookup_step_km=.02,lookup_max_distance_km=600.)
    actual=analysis.model_predictions(xy,values,query,settings)
    np.testing.assert_allclose(actual,np.broadcast_to([6.,-4.],actual.shape),atol=1e-12)
