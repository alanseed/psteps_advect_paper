"""Render the July supplement from paired BOM radar and LK archive records."""
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import gridfs
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as effects
from matplotlib.lines import Line2D
import numpy as np
from cartopy.io import shapereader
from pyproj import CRS, Transformer
from shapely.geometry import box
from shapely.ops import transform
from pysteps_param import get_db, get_rainfield_np, make_nc_name
from pysteps_param.db.core.state_io import get_oflow_state

from plot_e1_july_eulerian import CONFIG, METHOD, ROOT, STORM


def coastline(domain, extent):
    projector = Transformer.from_crs(4326, CRS.from_wkt(domain["projection"]["epsg"]),
                                     always_xy=True)
    view = box(*(1000 * np.array(extent)[[0, 2, 1, 3]]))
    path = shapereader.natural_earth(resolution="10m", category="physical", name="coastline")
    for coast in shapereader.Reader(path, bbox=(148, -36, 154, -31)).geometries():
        clipped = transform(projector.transform, coast).intersection(view)
        if not clipped.is_empty:
            for line in getattr(clipped, "geoms", [clipped]):
                yield np.asarray(line.coords).T / 1000


def main():
    db = get_db(target_db="BOM")
    domain = db.config.find_one({"kind": "domain", "name": "syd_1km"})
    research = db.client.BOM_advection
    sparse = gridfs.GridFS(research, collection="sparse_oflow")
    dx = domain["p_size"] / 1000
    x = domain["start_x"] / 1000 + dx * np.arange(domain["n_cols"])
    y = domain["start_y"] / 1000 + dx * np.arange(domain["n_rows"])
    extent = [x[0]-dx/2, x[-1]+dx/2, y[0]-dx/2, y[-1]+dx/2]
    sites = []
    for label, marker, summary in [("A", "+", "e1_july_eulerian_summary.json"),
                                   ("B", "x", "e1_july_eulerian_southwest_summary.json")]:
        point = json.loads((ROOT / "figs" / summary).read_text())["selected_point"]
        pos = (x[point["column"]], y[point["row"]])
        np.testing.assert_allclose(pos, np.array([point["x_m"], point["y_m"]]) / 1000)
        sites.append((label, marker, pos, point["wet_duration_hours"]))
    halo = [effects.withStroke(linewidth=3.2, foreground="white")]
    coast = list(coastline(domain, extent))
    assert dx == 1 and coast
    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.linewidth": .55})
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 7.55), sharex=True, sharey=True)
    fig.subplots_adjust(left=.105, right=.985, bottom=.115, top=.966, hspace=.15, wspace=.08)
    sl = slice(15, None, 25)
    times = [datetime(2025, 7, day, hour) for day in (1, 2) for hour in (0, 12)]
    for i, (ax, time) in enumerate(zip(axes.flat, times)):
        name = make_nc_name("syd_1km", "qpe", time, None, None)
        rain, rm = get_rainfield_np(db, name, missing_as_nan=True)
        flow, fm = get_oflow_state(db, name, expected_method=METHOD,
                                   expected_configuration_sha256=CONFIG)
        ref = fm["research_reference"]
        pair = research.pairs.find_one({"_id": ref["pair_id"]})
        assert pair["valid_time"] == time
        assert rm["valid_time"] == fm["valid_time"] == time.replace(tzinfo=timezone.utc)
        assert pair["storm_id"] == STORM and pair["actual_interval_seconds"] == 300
        assert pair["inputs"]["current"]["filename"] == name and pair["outcome"] == "vectors"
        assert rm["units"] == "mm/h" and fm["units"] == "m s-1" and fm["component_order"] == ["x", "y"]
        assert flow.shape == (2, len(y), len(x)) and rain.shape == flow.shape[1:]
        raw = sparse.get(pair["payload_id"]).read()
        assert sha256(raw).hexdigest() == pair["payload_sha256"] == ref["payload_sha256"]
        with np.load(BytesIO(raw), allow_pickle=False) as payload:
            xy = payload["projected_xy_m"][~payload["outlier_mask"]] / 1000
        assert len(xy) == pair["counts"]["accepted"] and np.isfinite(xy).all()
        ax.contour(x, y, np.ma.masked_invalid(rain), levels=[1.0], colors=[".65"], linewidths=.43)
        for cx, cy in coast:
            ax.plot(cx, cy, color=".25", lw=.78, ls="--")
        ax.scatter(*xy.T, s=1.9, color=".27", linewidths=0, zorder=3)
        arrows = ax.quiver(x[sl], y[sl], *flow[:, sl, sl], color="black", angles="xy",
                           scale_units="xy", scale=.90, width=.005, pivot="middle", zorder=4)
        for label, marker, pos, _ in sites:
            ax.plot(*pos, marker=marker, color="black", ms=8, mew=1.4,
                    path_effects=halo, zorder=5)
            ax.annotate(label, pos, xytext=(4, 4), textcoords="offset points",
                        weight="bold", path_effects=halo, zorder=6)
        ax.set(xlim=extent[:2], ylim=extent[2:], aspect="equal")
        ax.set_title(f"({chr(97+i)})  {time.day} July  {time:%H:%M} UTC", loc="left", fontsize=9)
        ax.set_title(f"{len(xy)} tracks", loc="right", fontsize=8, color=".3")
        if i % 2 == 0:
            ax.set_ylabel("Projected y (km)")
        if i >= 2:
            ax.set_xlabel("Projected x (km)")
        ax.tick_params(length=2.5, width=.55)
    handles = [Line2D([], [], lw=1, color=".65", label="1 mm h$^{-1}$ contour"),
               Line2D([], [], lw=.85, ls="--", color=".25", label="Coastline"),
               Line2D([], [], ls="", marker=".", color=".27", label="Accepted LK origin")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.075, .016),
               ncol=3, frameon=False, columnspacing=1.5)
    ax.quiverkey(arrows, .765, .039, 10, "10 m s$^{-1}$", coordinates="figure", labelpos="E")
    stem = ROOT / "figs/paper_figs/supp_figure_july_advection_maps"
    for suffix in (".pdf", ".png"):
        fig.savefig(stem.with_suffix(suffix), dpi=450, facecolor="white")
    plt.close(fig)
    stem.with_name(stem.name + "_caption.txt").write_text(
        "Radar rainfall and apparent rainfall advection during the July 2025 coastal low "
        "on the 1 km Terry Hills radar grid. Panels show (a) 1 July 00:00, (b) 1 July "
        "12:00, (c) 2 July 00:00 and (d) 2 July 12:00 UTC. The light grey contour marks "
        "a radar rain rate of 1 mm h⁻¹ at the indicated time. Dots mark the starting locations "
        "of all accepted Lucas–Kanade tracks from the preceding five-minute scan to that time. "
        "Arrows show the direction of rainfall-pattern motion reconstructed from the accepted "
        "vectors by ordinary kriging with a Matérn covariance model. Arrows are plotted every "
        "25 km, including where local tracks are sparse. Arrow length is proportional to speed "
        "on the same scale in all panels (reference arrow, 10 m s⁻¹). The dashed line marks "
        "the Natural Earth 1:10 million coastline. The fixed sites used in the time series "
        f"are A (+), an offshore maximum in cumulative duration above 1 mm h⁻¹ ({sites[0][3]:.1f} h), "
        f"and B (×), the maximum within the southwestern hills search area in Kangaroo Valley "
        f"({sites[1][3]:.1f} h). Durations are for the full event, 30 June–2 July 2025.\n", encoding="utf-8")


if __name__ == "__main__":
    main()
