from datetime import datetime, timedelta
from types import SimpleNamespace

import numpy as np
import pytest

from psteps_advect.event_characterisation import (
    moments, global_metadata, disagreement, freeze_document, publish,
    verify_document, persistence, stratify,
)


def test_population_moments_and_covariance():
    v = np.array([[1, 2], [3, 4], [5, 6]])
    m = moments(v)
    assert (m["mean_u"], m["mean_v"]) == (3, 4)
    assert m["sd_u"] == pytest.approx(np.sqrt(8/3))
    assert m["cov_uv"] == pytest.approx(8/3)
    assert m["corr_uv"] == pytest.approx(1)


def test_zero_singleton_and_constant_components():
    assert moments(np.empty((0, 2)))["mean_u"] is None
    single = moments([[1, 2]])
    assert single["mean_u"] == 1 and single["sd_u"] is None
    m = moments([[1, 1], [1, 2]])
    assert m["sd_u"] == 0 and m["corr_uv"] is None and m["cov_uv"] == 0
    with pytest.raises(ValueError):
        moments([[np.nan, 1]])


def global_result(xy=(3., -6.), correlation=.8, success=True):
    return SimpleNamespace(displacement_xy_pixels=np.array(xy), correlation=correlation,
                           success=success, valid_pixels=10000, evaluations=200,
                           elapsed_seconds=.1, message="ok")


def test_actual_interval_and_credibility_are_separate_from_raw_estimate():
    g = global_metadata(global_result(), 600, 1000)
    assert (g["u"], g["v"]) == (5, -10)
    assert g["credible"]
    poor = global_metadata(global_result(correlation=.4), 600, 1000)
    assert poor["u"] == 5 and not poor["credible"] and poor["status"] == "not_credible"
    assert disagreement([[5, -10]], poor)["rms_departure_m_s"] is None
    boundary = global_metadata(global_result(xy=(19., 0)), 300, 1000)
    assert not boundary["credible"]
    invalid = global_metadata(global_result(xy=(np.nan, np.nan), success=False), 300, 1000)
    assert invalid["u"] is None and invalid["displacement_xy_pixels"] == [None, None]
    with pytest.raises(ValueError):
        global_metadata(global_result(), 0, 1000)


def test_disagreement_uses_vector_squared_error():
    g = global_metadata(global_result(xy=(.3, .6)), 300, 1000)
    d = disagreement(np.array([[1, 2], [4, 6]]), g)
    assert d["mean_u_minus_global"] == 1.5
    assert d["mean_v_minus_global"] == 2
    assert d["rms_departure_m_s"] == pytest.approx(np.sqrt(12.5))


class Collection:
    def __init__(self):
        self.documents = {}

    def find_one(self, key):
        return self.documents.get(key["_id"])

    def insert_one(self, doc):
        assert doc["_id"] not in self.documents
        self.documents[doc["_id"]] = doc.copy()


def test_publication_is_idempotent_and_rejects_conflicts_and_corruption():
    c = Collection()
    doc = freeze_document(dict(_id="x", value=np.float64(2)))
    assert publish(c, doc)
    assert not publish(c, doc)
    with pytest.raises(ValueError, match="conflicts"):
        publish(c, freeze_document(dict(_id="x", value=3)))
    c.documents["x"]["value"] = 8
    with pytest.raises(ValueError, match="checksum"):
        verify_document(c.documents["x"])


def descriptor(t, value):
    return dict(valid_time=t, lk={**moments([[value, 2], [value+1, 3]])},
                global_motion=dict(credible=False), rejected_fraction=0,
                occupancy_10km=.1, support={str(b): dict(fraction=.1) for b in (5, 10, 25, 50)},
                rainfall={}, local_global={})


def test_persistence_matches_actual_slots_without_compacting_gaps():
    start = datetime(2025, 1, 1)
    docs = [descriptor(start+timedelta(minutes=5*i), i) for i in range(20) if i != 10]
    result = persistence(docs)
    # 19 original lag-one pairs minus the two involving the absent slot.
    assert result["lk_mean_u"]["5"]["n"] == 17
    assert result["lk_mean_u"]["5"]["correlation"] == pytest.approx(1)
    assert result["global_u"]["5"] == dict(n=0, correlation=None)
    assert result["occupancy_10km"]["5"]["correlation"] is None


def test_midrank_terciles_do_not_split_ties():
    events = [dict(storm_id=str(i), split="development", statistics={
        "rain_rain_fraction": dict(median=v), "rain_ordinary_stdev_db": dict(median=1.)})
              for i, v in enumerate([.1, .1, .1, .1, .2, .3])]
    boundaries, _ = stratify(events)
    assert len({e["strata"]["rain_rain_fraction"]["tercile"] for e in events[:4]}) == 1
    assert boundaries["rain_rain_fraction"]["n"] == 6


def test_global_estimator_sign_on_known_translated_texture():
    from scipy.ndimage import shift, gaussian_filter
    from pysteps_param.advection._global_translation import estimate_global_translation
    previous = gaussian_filter(np.random.default_rng(25).normal(size=(100, 100)), 2)
    current = shift(previous, (-2, 3), order=1, mode="constant", cval=np.nan)
    g = estimate_global_translation(previous, current, maximum_displacement_pixels=8,
                                    minimum_pixels=500, coarse_factor=2)
    assert g.success
    np.testing.assert_allclose(g.displacement_xy_pixels, [3, -2], atol=.05)
