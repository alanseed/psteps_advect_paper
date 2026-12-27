"""Summarise paired finite-domain controls and draw the experiment diagnostic."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

OUT = Path(__file__).resolve().parents[1] / "results/dense_velocity_spectrum_controls_v1"
BANDS = [(2.5, 5), (5, 10), (10, 20), (20, 40), (40, 85)]
COLOURS = {"untapered": ".55", "Tukey": "#1d6590", "Hann": "#993d26"}


def main():
    curves, comparisons, fits = [], [], []
    for beta in (2., 2.7, 3.4):
        rows = pd.read_csv(OUT/f"metrics_{beta}.csv")
        archive = np.load(OUT/f"spectra_{beta}.npz")
        power, target, k, fit = (archive[key] for key in ("power", "target", "k", "fit"))
        assert len(rows) == len(power) == 16*7*3 and np.isfinite(power).all()
        for window in COLOURS:
            crops = rows[(rows.window == window) & (rows.geometry == "crop")].sort_values("member")
            reference = power[crops.index]
            for geometry in rows.geometry.unique():
                selected = rows[(rows.window == window) & (rows.geometry == geometry)].sort_values("member")
                np.testing.assert_array_equal(selected.member, crops.member)
                estimated = power[selected.index]
                gain = selected.variance.to_numpy()/crops.variance.to_numpy()
                absolute = 10*np.log10(estimated/reference)
                shape = absolute - 10*np.log10(gain[:, None])
                for j, freq in enumerate(k):
                    curves.append(dict(beta=beta, window=window, geometry=geometry, wavelength=1/freq,
                        ensemble_power_vs_parent_db=10*np.log10(estimated[:, j].mean()/target[j]),
                        paired_power_db=np.median(absolute[:, j]), paired_shape_db=np.median(shape[:, j])))
                for lower, upper in BANDS:
                    band = fit & (1/k >= lower) & (1/k < upper)
                    for j, member in enumerate(selected.member):
                        comparisons.append(dict(beta=beta, window=window, geometry=geometry, member=member,
                             band=f"{lower:g}-{upper:g}", variance_ratio=gain[j],
                             power_db=np.median(absolute[j, band]), shape_db=np.median(shape[j, band]),
                             band_slope=-np.polyfit(np.log10(k[band]), np.log10(estimated[j, band]), 1)[0]))
                fits.append(dict(beta=beta, window=window, geometry=geometry,
                    slope=selected.fit_beta.median(), slope_bias=(selected.fit_beta-beta).mean(),
                    slope_rmse=np.sqrt(((selected.fit_beta-beta)**2).mean()), peak_db=selected.peak_db.median(),
                    slope_sd=selected.fit_beta.std(), variance_ratio=np.median(gain)))
    curves = pd.DataFrame(curves)
    curves.to_csv(OUT/"wavelength_comparison.csv", index=False)
    pd.DataFrame(comparisons).to_csv(OUT/"paired_bands.csv", index=False)
    pd.DataFrame(fits).to_csv(OUT/"fit_summary.csv", index=False)
    fig, axes = plt.subplots(2, 3, figsize=(10.4, 6), sharex=True, sharey="row", layout="constrained")
    for col, beta in enumerate((2., 2.7, 3.4)):
        subset = curves[(curves.beta == beta) & curves.wavelength.between(2.58, 83)]
        ax, bx = axes[:, col]
        ax.set_title(f"Prescribed β = {beta:g}")
        for name, colour in COLOURS.items():
            group = subset[(subset.window == name) & (subset.geometry == "crop")]
            ax.plot(group.wavelength, group.ensemble_power_vs_parent_db, label=name, c=colour, lw=1)
        for name, group in subset[(subset.window=="Hann") & (subset.geometry!="crop")].groupby("geometry"):
            tier, coverage = name.split("_")
            bx.plot(group.wavelength, group.paired_shape_db, c={"low":"#993d26","middle":".4","high":"#1d6590"}[tier],
                    ls="-" if coverage=="spread" else "--", lw=1, label=name.replace("_"," "))
        for panel in (ax, bx):
            panel.axhline(0, c="black", lw=.7)
            panel.set_xscale("log")
            panel.set_xlim(83, 2.58)
            panel.set_xticks([80,40,20,10,5,3], labels=["80","40","20","10","5","3"])
            panel.xaxis.set_minor_formatter(NullFormatter())
        bx.set_xlabel("Wavelength (km)")
    axes[0,0].set_ylabel("Crop / parent target (dB)")
    axes[1,0].set_ylabel("Hann: normalised reconstruction / crop (dB)")
    axes[0,0].legend(frameon=False, fontsize=8)
    axes[1,0].legend(frameon=False, fontsize=7, ncol=2)
    fig.savefig(OUT/"wavelength_comparison.pdf")
    fig.savefig(OUT/"wavelength_comparison.png", dpi=180)
    plt.close(fig)
    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != "sha256.json")
    (OUT/"sha256.json").write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},indent=2)+"\n")


if __name__ == "__main__":
    main()
