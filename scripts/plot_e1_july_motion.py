"""Illustrate the July challenge using frozen E1 global and mean-LK metadata."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable

STORM = "6b02748b146d6af5e47fae42"
ROOT = Path.home()/"data/alan/psteps_advect_data/runs/paper/event_characterisation"


def plot(source, out, figdir):
    for path in (out, figdir):
        ensure_writable(path)
    verification = json.loads((source/"verification.json").read_text())
    for name in ("per_time.jsonl", "experiment.json", "summary.json"):
        if sha256((source/name).read_bytes()).hexdigest() != verification["files"][name]:
            raise ValueError("Frozen E1 source checksum mismatch")
    settings = json.loads((source/"experiment.json").read_text())
    records = [json.loads(line) for line in (source/"per_time.jsonl").read_text().splitlines()
               if json.loads(line)["storm_id"] == STORM]
    records.sort(key=lambda r: r["valid_time"])
    if not records:
        raise ValueError("July event missing from source")
    by_time = {datetime.fromisoformat(r["valid_time"]).replace(tzinfo=timezone.utc): r for r in records}
    if len(by_time) != len(records):
        raise ValueError("Duplicate event timestamps")
    step = timedelta(seconds=settings["product"]["timestep"])
    first, last = min(by_time), max(by_time)
    n = (last-first)/step
    if n != int(n):
        raise ValueError("Event endpoints not on a common cadence")
    times = [first+i*step for i in range(int(n)+1)]
    if not set(by_time).issubset(times):
        raise ValueError("Off-grid source timestamp")
    rows = []
    for t in times:
        r = by_time.get(t)
        row = dict(valid_time_utc=t.isoformat(),
                   source_outcome=r["source_outcome"] if r else "absent_record",
                   global_status=r["global_motion"]["status"] if r else "absent_record",
                   global_u=None, global_v=None, lk_mean_u=None, lk_mean_v=None)
        if r:
            row.update(lk_mean_u=r["lk"]["mean_u"], lk_mean_v=r["lk"]["mean_v"])
            if r["global_motion"]["credible"]:
                row.update(global_u=r["global_motion"]["u"], global_v=r["global_motion"]["v"])
        rows.append(row)
    out.mkdir(parents=True, exist_ok=False)
    shutil.copy2(__file__, out/"plot_source.py")
    with (out/"timeseries.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 4.1), sharex=True)
    for i, (c, ax) in enumerate(zip(("u", "v"), axes)):
        for key, style, colour, label in (("global_"+c, "-", "black", "Global"),
                                          ("lk_mean_"+c, "--", "0.6", "Mean LK")):
            vals = np.array([r[key] if r[key] is not None else np.nan for r in rows])
            ax.plot(times, vals, color=colour, ls=style, lw=.8, label=label)
        ax.set_axisbelow(True)
        ax.grid(True, which="major", axis="both", color="0.86", linewidth=.5)
        ax.axhline(0, color="0.8", lw=.6, zorder=0)
        ax.set_ylabel(f"{c.upper()} (m/s)")
        ax.text(.015, .96, f"({chr(97+i)})", transform=ax.transAxes, va="top")
    axes[0].legend(frameon=False, loc="upper right", ncol=2)
    utc = timezone.utc
    axes[1].xaxis.set_major_locator(mdates.AutoDateLocator(tz=utc, minticks=4, maxticks=7))
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M", tz=utc))
    axes[1].set_xlabel("Time (UTC)")
    axes[1].set_xlim(first, last)
    fig.tight_layout()
    figdir.mkdir(parents=True, exist_ok=True)
    name = "e1_july_motion_timeseries"
    paths = []
    for extension in ("pdf", "png"):
        p = figdir/f"{name}.{extension}"
        fig.savefig(p, dpi=400)
        paths.append(p)
    plt.close(fig)
    global_n = sum(r["global_u"] is not None for r in rows)
    caption = ("Apparent-motion descriptors through the July coastal-low challenge event. "
               "Panels (a) projected U and (b) projected V show credible whole-image global "
               "translation (solid black) and the arithmetic mean of accepted sparse LK vectors "
               "(dashed grey), in m/s. Values are the stored five-minute E1 estimates without "
               "temporal smoothing or interpolation. Velocities use the actual source intervals; "
               "timestamps are the current-field nominal valid times. The complete catalogue event "
               "runs from 30 June 2025 03:55 to 2 July 2025 23:20 UTC, not just the "
               "calendar days 1–3 July. Of 810 planned pairs, 809 have accepted LK vectors and "
               "credible global estimates; the first pair has an unavailable predecessor and is "
               "left missing. The horizontal reference is zero motion. Components are projected "
               "x/y apparent rainfall motion, not atmospheric wind. Local/global agreement does "
               "not establish accuracy against truth, and temporal component changes do not "
               "measure spatial rotation or shear. Those were identified qualitatively by the "
               "researcher's rain-view inspection and require spatial diagnostics for quantification. "
               f"Source: syd_2025_characterisation_v1; storm {STORM}.")
    caption_path = figdir/f"{name}_caption.txt"
    caption_path.write_text(caption+"\n")
    paths.append(caption_path)
    # Verify count/missingness rather than silently plotting a compacted time axis.
    assert len(rows) == len(records) == 810 and global_n == 809
    assert rows[0]["global_u"] is None and rows[0]["lk_mean_u"] is None
    assert rows[0]["valid_time_utc"] == "2025-06-30T03:55:00+00:00"
    assert rows[-1]["valid_time_utc"] == "2025-07-02T23:20:00+00:00"
    summary = dict(storm_id=STORM, source_run="syd_2025_characterisation_v1",
                   source_archive=str(source), time_slots=len(rows), credible_global=global_n,
                   source_outcomes=dict(Counter(r["source_outcome"] for r in rows)),
                   first_utc=rows[0]["valid_time_utc"], last_utc=rows[-1]["valid_time_utc"],
                   global_ranges={c: [min(r["global_"+c] for r in rows if r["global_"+c] is not None),
                                      max(r["global_"+c] for r in rows if r["global_"+c] is not None)]
                                  for c in ("u", "v")},
                   source_sha256={n: verification["files"][n] for n in ("per_time.jsonl", "experiment.json", "summary.json")},
                   plotting_source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                   timeseries_csv_sha256=sha256((out/"timeseries.csv").read_bytes()).hexdigest(),
                   outputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
                   database_writes=False, verification="source hashes, counts, missingness and UTC endpoints passed")
    atomic_json(out/"summary.json", summary)
    atomic_json(figdir/f"{name}.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=ROOT/"syd_2025_characterisation_v1")
    p.add_argument("--archive", type=Path, default=ROOT/"july_timeseries_utc_v2")
    p.add_argument("--fig-dir", type=Path, default=Path(__file__).resolve().parents[1]/"figs")
    a = p.parse_args()
    plot(a.source, a.archive, a.fig_dir)
