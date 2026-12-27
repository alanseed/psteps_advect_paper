"""Plot wet-endpoint temporal vector semivariograms at the two July event sites."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FIGS = Path(__file__).resolve().parents[1] / "figs"
STEM = FIGS / "paper_figs" / "supp_figure_july_temporal_variogram"


def estimate(point, filename):
    data = pd.read_csv(FIGS / filename)
    data.index = pd.to_datetime(data["valid_time_utc"], utc=True)
    if not data.index.is_unique:
        raise ValueError(f"Duplicate valid times at point {point}")
    motion = data.loc[data["rain_mm_h"] > 1, ["u_m_s", "v_m_s"]]
    motion = motion[np.isfinite(motion).all(axis=1)]
    rows = []
    for lag in range(5, 121, 5):
        delta = (motion - motion.shift(freq=pd.Timedelta(minutes=lag))).dropna()
        squared_change = delta.pow(2).sum(axis=1)
        mean_square = squared_change.mean()
        rows.append((point, lag, len(delta), mean_square / 2, np.sqrt(mean_square)))
    return pd.DataFrame(rows, columns=[
        "point", "lag_minutes", "wet_pairs", "semivariance_m2_s2", "rms_change_m_s"
    ])


def main():
    curves = pd.concat([
        estimate("A", "e1_july_eulerian_timeseries.csv"),
        estimate("B", "e1_july_eulerian_southwest_timeseries.csv"),
    ], ignore_index=True)
    curves.to_csv(STEM.with_name(STEM.name + "_curves.csv"), index=False)

    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(6, 3.6), layout="constrained")
    for point, colour, style in [("A", "0.12", "-"), ("B", "0.4", "--")]:
        curve = curves[curves.point == point]
        ax.plot(curve.lag_minutes, curve.semivariance_m2_s2, color=colour,
                linestyle=style, lw=1.6, label=f"Point {point}")
    ax.set(xlabel="Time lag (min)", ylabel=r"Vector semivariance (m$^2$ s$^{-2}$)",
           xticks=[5, 15, 30, 45, 60, 75, 90, 105, 120], ylim=(0, None))
    ax.grid(axis="both", color="0.85", lw=.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", frameon=False)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(STEM.with_suffix("." + ext), dpi=300)
    plt.close(fig)
    caption = (
        "Temporal semivariograms of apparent rainfall motion at the offshore site (A, solid line) and "
        "the Kangaroo Valley site (B, dashed line) during the Sydney coastal-low event, 30 June to "
        "2 July 2025 UTC. At each five-minute lag from 5 to 120 min, each curve gives half "
        "the mean squared change in the ordinary-kriged Lucas–Kanade velocity vector, "
        "summing the squared changes in its two projected components. Each pair contributes "
        "once when both endpoint velocities are available and local radar rain rate exceeds "
        "1 mm h⁻¹ at both endpoints, irrespective of rainfall between them. At lags of 5, "
        "60 and 120 min, respectively, the estimates use 408, 367 and 346 pairs at A and "
        "450, 410 and 380 pairs at B. Pairs can share observations."
    )
    STEM.with_name(STEM.name + "_caption.txt").write_text(caption, encoding="utf-8")


if __name__ == "__main__":
    main()
