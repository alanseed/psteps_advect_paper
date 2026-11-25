"""Independent read-back checks for a completed E1 database publication."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import statistics

import numpy as np
from pysteps_param import get_db
from pysteps_param_bom_cases.event_lk import FieldCache

from psteps_advect.cases_io import ResearchStore, atomic_json, digest
from psteps_advect.event_characterisation import verify_document, inventory


def bilinear_correlation(previous, current, displacement):
    """Evaluate the stored shift explicitly, without the optimizer/map_coordinates."""
    yy, xx = np.mgrid[21:previous.shape[0]-21, 21:previous.shape[1]-21]
    x, y = xx+displacement[0], yy+displacement[1]
    ix, iy = np.floor(x).astype(int), np.floor(y).astype(int)
    fx, fy = x-ix, y-iy
    shifted = ((1-fx)*(1-fy)*current[iy, ix]+fx*(1-fy)*current[iy, ix+1]
               +(1-fx)*fy*current[iy+1, ix]+fx*fy*current[iy+1, ix+1])
    a = previous[21:-21, 21:-21]
    valid = np.isfinite(a) & np.isfinite(shifted)
    return float(np.corrcoef(a[valid], shifted[valid])[0, 1])


def verify(run_id, archive):
    db = get_db(target_db="BOM_advection")
    run = db.characterisation_runs.find_one({"_id": run_id})
    if run["status"] != "complete":
        raise ValueError("Completed publication required")
    manifest = run["manifest"]
    assert digest(manifest) == run["manifest_sha256"]
    source, field_run, jobs, storms = inventory(db, manifest["source_lk_run"], manifest["field_parameter_run"], manifest["pilot"])
    docs = list(db.advection_characterisation.find({"run_id": run_id}).sort([("storm_id", 1), ("valid_time", 1)]))
    events = list(db.event_characterisation.find({"run_id": run_id}).sort("storm_id", 1))
    assert len(docs) == len(jobs) == manifest["pair_count"]
    source_by_id = {p["_id"]: (p, f) for p, f in jobs}
    support_root = Path.home()/"data/alan/psteps_advect_data/runs/paper/feature_support/syd_2025_support_v1"
    with (support_root/"per_time.csv").open() as stream:
        support = {(r["storm_id"], r["valid_time"]): r for r in csv.DictReader(stream)}
    max_rms_error = 0.
    for d in docs:
        verify_document(d)
        p, f = source_by_id[d["source_pair_id"]]
        assert d["source_pair_sha256"] == digest(p) and d["rainfall_parameter_sha256"] == digest(f)
        row = support[(d["storm_id"], str(d["valid_time"]))]
        if d["source_outcome"] == "unavailable":
            assert d["occupancy_10km"] is None and d["lk"]["mean_u"] is None
            assert d["global_motion"]["status"] == "unavailable_input"
            continue
        assert d["counts"] == p["counts"]
        assert d["lk"]["n"] == p["counts"]["accepted"]
        for b in (5, 10, 25, 50):
            assert d["support"][str(b)]["occupied"] == int(row[f"occupied_{b}km"])
            assert d["support"][str(b)]["fraction"] == float(row[f"fraction_{b}km"])
        assert d["occupancy_10km"] == float(row["fraction_10km"])
        if d["lk"]["n"]:
            np.testing.assert_allclose([d["lk"]["mean_u"], d["lk"]["mean_v"]],
                                       p["accepted_summary"]["mean_velocity_m_s"], atol=1e-10, rtol=0)
        if d["lk"]["n"] > 1:
            np.testing.assert_allclose([d["lk"]["sd_u"], d["lk"]["sd_v"]],
                                       p["accepted_summary"]["stdev_velocity_m_s"], atol=1e-10, rtol=0)
        g = d["global_motion"]
        if g["success"]:
            np.testing.assert_allclose([g["u"], g["v"]],
                np.asarray(g["displacement_xy_pixels"])*manifest["domain"]["p_size"]/d["actual_interval_seconds"], atol=1e-12, rtol=0)
        if g["credible"] and d["lk"]["n"]:
            m = d["lk"]
            expected = np.sqrt((m["mean_u"]-g["u"])**2+(m["mean_v"]-g["v"])**2+
                               (m["sd_u"] or 0)**2+(m["sd_v"] or 0)**2)
            error = abs(expected-d["local_global"]["rms_departure_m_s"])
            max_rms_error = max(max_rms_error, error)
            assert error < 1e-10
    grouped = defaultdict(list)
    for d in docs:
        grouped[d["storm_id"]].append(d)
    assert len(events) == len(grouped)
    for e in events:
        verify_document(e)
        assert e["pairs"] == len(grouped[e["storm_id"]])
        for key, getter in (("lk_mean_u", lambda d: d["lk"]["mean_u"]),
                            ("occupancy_10km", lambda d: d["occupancy_10km"]),
                            ("rain_rain_fraction", lambda d: d["rainfall"]["rain_fraction"])):
            vals = [getter(d) for d in grouped[e["storm_id"]] if getter(d) is not None]
            assert e["statistics"][key]["n"] == len(vals)
            assert e["statistics"][key]["median"] == (statistics.median(vals) if vals else None)
    # Independently inspect two available LK fields per month, selected by count.
    months = defaultdict(list)
    for d in docs:
        if d["source_outcome"] == "vectors":
            months[d["valid_time"].month].append(d)
    selected = []
    for month in sorted(months):
        ordered = sorted(months[month], key=lambda d: (d["lk"]["n"], d["valid_time"]))
        selected += [ordered[0], ordered[-1]]
    cache = FieldCache(db.client[source["manifest"]["source_database"]], source["manifest"]["product"])
    store = ResearchStore(db)
    max_mean_error = max_sd_error = max_correlation_error = 0.
    for d in selected:
        p, _ = source_by_id[d["source_pair_id"]]
        raw = store.fs.get(p["payload_id"]).read()
        assert sha256(raw).hexdigest() == p["payload_sha256"]
        with np.load(BytesIO(raw), allow_pickle=False) as arrays:
            v = arrays["velocity_m_s"][~arrays["outlier_mask"]]
        for i, component in enumerate(("u", "v")):
            max_mean_error = max(max_mean_error, abs(statistics.mean(v[:, i].tolist())-d["lk"]["mean_"+component]))
            if len(v) > 1:
                max_sd_error = max(max_sd_error, abs(statistics.pstdev(v[:, i].tolist())-d["lk"]["sd_"+component]))
        g = d["global_motion"]
        if g["success"]:
            _, a = cache(p["inputs"]["previous"])
            _, b = cache(p["inputs"]["current"])
            max_correlation_error = max(max_correlation_error, abs(bilinear_correlation(a, b, g["displacement_xy_pixels"])-g["correlation"]))
    assert max(max_mean_error, max_sd_error, max_correlation_error) < 1e-9
    for name, checksum in json.loads((archive/"verification.json").read_text())["files"].items():
        assert sha256((archive/name).read_bytes()).hexdigest() == checksum
    result = dict(status="passed", pairs=len(docs), storms=len(events),
                  accepted_vectors=sum(d["lk"]["n"] or 0 for d in docs),
                  global_outcomes=dict(Counter(d["global_motion"]["status"] for d in docs)),
                  independent_monthly_fields=len(selected), maximum_mean_error=max_mean_error,
                  maximum_sd_error=max_sd_error, maximum_global_correlation_error=max_correlation_error,
                  maximum_rms_identity_error=max_rms_error, all_support_fractions_match_completed_archive=True,
                  source_code_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    atomic_json(archive/"independent_verification.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    verify(args.run_id, args.archive)
