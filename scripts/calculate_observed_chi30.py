"""Extract the Sydney event-time evolution index using archived baseline LK motion."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from pysteps_param import get_db
from pysteps_param.rain_stats_compute import correlation_length

RUN = "syd_2025_archive_v2"
PANEL = {
    "6b02748b146d6af5e47fae1c": "February",
    "6b02748b146d6af5e47fae33": "April",
    "6b02748b146d6af5e47fae42": "July",
    "6b02748b146d6af5e47fae59": "September",
    "6b02748b146d6af5e47fae72": "December",
}


def calculate(doc):
    md = doc["metadata"]
    scales = np.asarray(doc["wave_lengths"])
    assert md["time_delta"] == 300 and md["correlation_time_definition"] == "ar_acf_sum_including_zero_v2"
    assert np.all(np.diff(scales) < 0) and scales[3] < 30 < scales[2]
    storm = md["archive"]["storm_id"]
    row = dict(storm_id=storm, valid_time_utc=md["valid_time"].isoformat() + "Z",
               case=PANEL.get(storm, ""), parameter_id=str(doc["_id"]),
               temporal_status=doc["temporal_status"])
    times = []
    for name, i in (("lower", 3), ("upper", 2)):
        r1, r2 = doc["lag_1"][i], doc["lag_2"][i]
        tau = correlation_length(r1, r2, 5)
        row.update({f"{name}_km": scales[i], f"{name}_lag1": r1, f"{name}_lag2": r2,
                    f"{name}_tau_min": tau if np.isfinite(tau) and tau > 0 else None})
        times.append(row[f"{name}_tau_min"])
    row.update(tau30_min=None, chi30=None, reason=doc.get("temporal_reason") or "")
    if all(t is not None for t in times):
        weight = math.log(30 / scales[3]) / math.log(scales[2] / scales[3])
        row["tau30_min"] = math.exp((1 - weight) * math.log(times[0]) + weight * math.log(times[1]))
        row["chi30"] = 5 / row["tau30_min"]
        assert not row["reason"]
    elif not row["reason"]:
        row["reason"] = "undefined_AR2_at_bracketing_scale"
    return row


def main(output):
    db = get_db(target_db="BOM")
    run = db.archive_runs.find_one({"_id": RUN, "status": "complete"})
    query = {"metadata.archive.run_id": RUN, "metadata.domain": "syd_1km",
             "metadata.product": "qpe", "metadata.cascade_name": "standard",
             "metadata.base_time": None, "metadata.ensemble": None,
             "metadata.archive.support_only": False}
    rows = sorted(map(calculate, db.params.find(query)), key=lambda r: r["valid_time_utc"])
    research = db.client.BOM_advection
    source = research.pairs.find({"run_id": run["manifest"]["lk_run"]}, {"storm_id": 1, "valid_time": 1})
    expected = {(p["storm_id"], p["valid_time"].isoformat() + "Z") for p in source}
    assert {(r["storm_id"], r["valid_time_utc"]) for r in rows} == expected
    assert len(expected) == len(rows) == run["manifest"]["event_fields"]
    assert len({r["valid_time_utc"] for r in rows}) == len(rows)
    output.mkdir(parents=True, exist_ok=True)
    path = output / "per_time.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(archive=RUN, manifest_sha256=run["manifest_sha256"],
                   method=run["manifest"]["method"], csv_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                   storm_count=len({r["storm_id"] for r in rows}), times=len(rows),
                   reasons=dict(Counter(r["reason"] or "defined" for r in rows)), groups={})
    for case in ["", *PANEL.values()]:
        group = [r for r in rows if r["case"] == case]
        values = [r["chi30"] for r in group if r["chi30"] is not None]
        summary["groups"][case or "outside_panel"] = dict(
            total=len(group), defined=len(values), median=float(np.median(values)))
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
