"""Render the two Supplement 1 point series from their archived CSV exports."""

from datetime import timezone
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd


FIGS = Path(__file__).resolve().parents[1] / "figs"
PANELS = [
    ("u_m_s", r"$U$ (m s$^{-1}$)"),
    ("v_m_s", r"$V$ (m s$^{-1}$)"),
    ("nearest_accepted_lk_km", "Nearest LK\n(km)"),
    ("rain_mm_h", "Rain rate\n" + r"(mm h$^{-1}$)"),
]


def render(point, suffix, site):
    data = pd.read_csv(FIGS / f"e1_july_eulerian{suffix}_timeseries.csv")
    times = pd.to_datetime(data["valid_time_utc"], utc=True)
    wet_times = times[data["rain_gt_1"].eq(True)]
    half_slot = pd.Timedelta(minutes=2.5)
    fig, axes = plt.subplots(4, 1, figsize=(9, 7.3), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1, .85, .7]},
                             layout="constrained")
    for i, (ax, (column, label)) in enumerate(zip(axes, PANELS)):
        # Merge adjacent wet slots to avoid seams when rendering the shading.
        for _, run in wet_times.groupby(wet_times.diff().ne(2 * half_slot).cumsum()):
            ax.axvspan(run.iloc[0] - half_slot, run.iloc[-1] + half_slot,
                       color="0.86", lw=0, zorder=0)
        ax.plot(times, data[column], color="0.15", lw=.8)
        ax.set_ylabel(label)
        ax.text(.008, .94, f"({chr(97 + i)})", transform=ax.transAxes, va="top")
        ax.grid(color="0.77", lw=.4)
        if i < 2:
            ax.axhline(0, color="0.55", lw=.6, zorder=1)
    axes[2].set_ylim(bottom=0)
    axes[3].set_ylim(bottom=0)
    axes[3].axhline(1, color="0.35", ls="--", lw=.7)
    axes[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=[0, 12], tz=timezone.utc))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M", tz=timezone.utc))
    axes[-1].set(xlabel="Time (UTC)", xlim=(times.iloc[0], times.iloc[-1]))

    stem = FIGS / "paper_figs" / f"supp_figure_july_point_{point.lower()}_timeseries"
    for extension in ("png", "pdf", "svg"):
        fig.savefig(stem.with_suffix("." + extension), dpi=300)
    plt.close(fig)
    caption = (
        f"Apparent rainfall motion at point {point}, {site}, during the Sydney coastal-low "
        "event from 30 June 2025 at 03:55 to 2 July 2025 at 23:20 UTC. Panels (a) and (b) "
        "show the projected velocity components U and V reconstructed by ordinary kriging "
        "of accepted Lucas–Kanade (LK) vectors using a Matérn covariance model. Panel (c) "
        "shows the distance from the point to the nearest accepted LK track origin on the "
        "preceding radar image. Motion is plotted at the time of the second image in each "
        "pair. Panel (d) shows local radar rain rate. Grey shading in all panels marks "
        "five-minute intervals centred on observations when local rain rate exceeded "
        f"1 mm h⁻¹ (dashed line in panel d), totalling {len(wet_times) / 12:.1f} h."
    )
    stem.with_name(stem.name + "_caption.txt").write_text(caption, encoding="utf-8")


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    render("A", "", "an offshore maximum in cumulative wet duration")
    render("B", "_southwest", "the maximum in cumulative wet duration within the Kangaroo Valley search area")
