"""Render standardised LK densities from archived per-storm histograms."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .cases_io import atomic_json
from .lk_marginals import FIGS, POPULATIONS


def density_statistics(hist, edges, frames, draws, factor=20):
    """Coarsen bins without tail loss; bootstrap the equal-time ratio."""
    hist, edges, frames = map(np.asarray, (hist, edges, frames))
    if factor < 1 or hist.shape[-1] % factor or len(edges) != hist.shape[-1] + 1:
        raise ValueError("Coarse bins must exactly partition the archived histogram")
    coarse = hist.reshape(hist.shape[:-1] + (-1, factor)).sum(axis=-1)
    coarse_edges = edges[::factor]
    if frames.sum() <= 0 or np.any(draws @ frames <= 0):
        raise ValueError("No eligible fields in aggregate or bootstrap replicate")
    if not np.allclose(coarse.sum(axis=-1), frames):
        raise ValueError("Archived histogram mass does not match eligible fields")
    widths = np.diff(coarse_edges)
    density = coarse.sum(axis=0) / frames.sum() / widths
    boot = (draws @ coarse) / (draws @ frames)[:, None] / widths
    return {"edges": coarse_edges.tolist(), "density": density.tolist(),
            "ci95": np.quantile(boot, [.025, .975], axis=0).tolist()}


def render_density(summary_path, figdir):
    """Use the original bootstrap settings without database access."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    summary = json.loads(summary_path.read_text())
    archive_path = summary_path.with_name("storm_histograms.npz")
    settings = summary["settings"]
    with np.load(archive_path, allow_pickle=False) as archive:
        n = len(archive["storm_ids"])
        rng = np.random.default_rng(settings["bootstrap_seed"])
        draws = rng.multinomial(n, np.full(n, 1 / n),
                               size=settings["bootstrap_replicates"]).astype(float)
        results = {name: {
            component: density_statistics(archive["z"][p, c], archive["z_edges"],
                                          archive["frames"][p, c], draws)
            for c, component in enumerate(("U", "V"))}
            for p, name in enumerate(POPULATIONS)}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42})
    figdir.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.0), layout="constrained", sharey=True)
    for c, (axis, component) in enumerate(zip(axes, ("U", "V"))):
        accepted = results["accepted"][component]
        edges = np.asarray(accepted["edges"])
        low, high = np.asarray(accepted["ci95"])
        axis.fill_between(edges, np.r_[low, low[-1]], np.r_[high, high[-1]],
                          step="post", color=".85", linewidth=0)
        for name, color, style, label in (("accepted", "k", "-", "Accepted"),
                                         ("tracked", ".4", "--", "Pre-filter")):
            axis.stairs(results[name][component]["density"], edges, color=color,
                        linestyle=style, linewidth=1.15, label=label)
        x = np.linspace(-4, 4, 801)
        axis.plot(x, np.exp(-x*x/2) / np.sqrt(2*np.pi), color=".25",
                  linestyle=":", linewidth=1.2, label="Standard Normal")
        axis.set(xlim=(-4, 4), ylim=(0, None), xlabel="Standardised velocity")
        axis.text(.03, .96, f"({chr(97+c)}) {component}", transform=axis.transAxes, va="top")
        if c == 0:
            axis.set_ylabel("Probability density")
    axes[0].legend(loc="upper right", frameon=False, fontsize=8)
    for extension in ("pdf", "png"):
        fig.savefig(figdir / f"lk_marginal_density.{extension}", dpi=400)
    plt.close(fig)
    accepted = summary["results"]["accepted"]
    labels = {"too_few_vectors": "fewer than two vectors",
              "constant_component": "constant component", "invalid_scale": "undefined scale"}
    exclusions = []
    for key, count in summary["excluded"].items():
        population, component, reason = key.split("_", 2)
        exclusions.append(f"{population} {component}: {count:,} ({labels[reason]})")
    exclusion_text = "; ".join(exclusions) or "none"
    caption = (
        "Standardised LK velocity marginal densities. Panels (a) U and (b) V show "
        f"projected-grid components from the 2025 Sydney radar catalogue ({n} storms; "
        f"source run {settings['source_run']}). Solid black curves describe accepted "
        "tracks; dashed grey curves describe all successful tracks before outlier rejection; "
        "the dotted curve is the standard Normal density. Within each valid time, component "
        "and population, velocities are centred by their sample mean and divided by their "
        "population standard deviation (ddof=0). Each eligible valid time has equal weight, "
        "regardless of vector count; longer storms consequently contribute more valid times. "
        "Each population uses its own fitted parameters. Histograms have bin width 0.1, formed "
        "by summing 20 adjacent archived 0.005-wide bins without smoothing. Density is normalised "
        "over the full archived range [-32,32]; the display is restricted to [-4,4] without "
        "renormalising the visible portion or discarding tails. No declustering, dense interpolation, "
        "vector thinning or additional support filtering is applied. "
        f"Each accepted component contains {accepted['U']['fields']:,} valid times and "
        f"{accepted['U']['vectors']:,} vectors; each pre-filter component contains "
        f"{summary['results']['tracked']['U']['vectors']:,} vectors. "
        f"The {summary['source_outcomes'].get('unavailable', 0)} unavailable input pairs "
        "are excluded. Component samples with fewer than two vectors, constant values or "
        f"undefined scale are also excluded and recorded in the source summary: {exclusion_text}. "
        "Light-grey shading gives pointwise 95% bootstrap intervals for the accepted density "
        f"({settings['bootstrap_replicates']:,} whole-storm resamples; seed {settings['bootstrap_seed']}). "
        "The equal-time ratio is recomputed in each replicate, using the same storm draws as "
        "the PIT and Q–Q diagnostics. These bands describe between-event sampling uncertainty; "
        "they are neither simultaneous bands nor a Gaussian-null acceptance envelope. "
        "Mean and scale are fitted from the displayed samples; spatial and temporal dependence, "
        "small samples and filtering affect interpretation. These are qualitative marginal "
        "diagnostics, not calibrated Normality tests or evidence of joint Gaussianity or independence.")
    (figdir / "lk_marginal_density_caption.txt").write_text(caption + "\n")
    provenance = {
        "source_summary_sha256": hashlib.sha256(summary_path.read_bytes()).hexdigest(),
        "source_histograms_sha256": hashlib.sha256(archive_path.read_bytes()).hexdigest(),
        "source_settings": settings,
        "render_software_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "bin_width": 0.1, "display_limits": [-4, 4], "results": results}
    atomic_json(figdir / "lk_marginal_density.json", provenance)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--fig-dir", type=Path, default=FIGS)
    args = parser.parse_args(argv)
    render_density(args.summary, args.fig_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
