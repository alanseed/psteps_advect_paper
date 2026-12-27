"""Rainfall observation mapping preserves masks, wet limits and internal state."""
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path

import numpy as np

spec=spec_from_file_location('limits_audit',Path(__file__).resolve().parents[1]/'scripts/audit_e5_observation_limits.py')
audit=module_from_spec(spec);spec.loader.exec_module(audit)


def test_observation_mapping_thresholds_only_the_emitted_image():
    raw=np.array([[-10.,-.1,0.,5.,np.nan]])
    original=raw.copy()
    observed=audit.rainfall_image(raw)
    np.testing.assert_allclose(observed,[[-.1,-.1,0.,5.,np.nan]],atol=1e-12,equal_nan=True)
    np.testing.assert_array_equal(raw,original)


def test_observation_mapping_does_not_invent_an_upper_rainfall_cap():
    raw=np.array([[21.29049799210329,25.553278710145086]])
    np.testing.assert_allclose(audit.rainfall_image(raw),raw,atol=1e-12)
