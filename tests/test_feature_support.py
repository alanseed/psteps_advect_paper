import numpy as np
import pytest

from psteps_advect.feature_support import domain_geometry, occupancy, make_row, event_summaries


def test_cell_edge_origin_and_denominators():
    g = domain_geometry(dict(p_size=1000, n_cols=250, n_rows=250, start_x=-124500, start_y=-124500))
    assert g == {"origin_m": [-125000., -125000.], "size_km": [250., 250.]}
    # Centres of source pixels 9 and 10 straddle a true 10-km cell-edge boundary.
    xy = (np.array([[-115500., -124500.], [-114500., -124500.]]) - g["origin_m"])/1000
    r = occupancy(xy, g["size_km"])
    assert [r[str(b)]["total"] for b in (5, 10, 25, 50)] == [2500, 625, 100, 25]
    assert r["10"]["occupied"] == 2


def test_boundaries_and_duplicate_features_do_not_add_coverage():
    xy = np.array([[0, 0], [9.999, 9.999], [10, 0], [10, 10], [10, 10], [249.999, 249.999]])
    r = occupancy(xy, [250, 250])["10"]
    assert r["occupied"] == 4
    assert r["fraction"] == 4/625


def test_only_complete_boxes_with_no_boxes_at_large_scale():
    r = occupancy(np.array([[.1, .1], [20, 0], [0, 20], [24, 24]]), [25, 25], scales=(10, 50))
    assert r["10"] == {"total": 4, "occupied": 1, "fraction": .25}
    assert r["50"] == {"total": 0, "occupied": 0, "fraction": None}


@pytest.mark.parametrize("xy", [[[250, 1]], [[-1, 1]], [[1, np.nan]], [1, 2]])
def test_invalid_locations_are_not_clipped(xy):
    with pytest.raises(ValueError):
        occupancy(xy, [250, 250])


def test_empty_valid_support_differs_from_unavailable_and_one_feature_is_valid():
    geom = {"size_km": [250, 250]}
    empty = make_row(dict(storm_id="s", valid_time="t0", outcome="no_features"), np.empty((0, 2)), geom)
    absent = make_row(dict(storm_id="s", valid_time="t1", outcome="unavailable"), None, geom)
    one = make_row(dict(storm_id="s", valid_time="t2", outcome="vectors"), np.array([[1, 1]]), geom)
    assert empty["fraction_10km"] == 0
    assert absent["fraction_10km"] is None
    assert one["fraction_10km"] == 1/625
    e = event_summaries([empty, absent, one], ["s"])[0]
    assert (e["pairs"], e["available"], e["unavailable"], e["zero_features"]) == (3, 2, 1, 1)
    assert e["occupancy"]["10"]["median"] == .5/625
    assert e["occupancy"]["10"]["n"] == 2


def test_event_medians_do_not_pool_vectors_or_cross_events():
    rows = [dict(storm_id=s, support_status="available", n_accepted=n,
                 **{f"fraction_{b}km": f for b in (5, 10, 25, 50)})
            for s, n, f in [("a", 1, .1), ("a", 100, .9), ("b", 2, .2)]]
    a, b = event_summaries(rows, ["a", "b"])
    assert a["occupancy"]["10"]["median"] == .5
    assert b["occupancy"]["10"]["median"] == .2
