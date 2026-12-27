"""Read-only source checks and independent verification of the motion figure.

Writes only the figure validation report. Uses the rainfall paper's full-FFT
routine directly on six evenly spaced available dense fields.
"""
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

import bson
import numpy as np
from PIL import Image

from figure_motion_power_spectra import CACHE, OUTPUT, RAINFALL_PAPER, SOURCE


def main():
    with np.load(CACHE / "spectra.npz", allow_pickle=False) as data:
        x = data["log_frequency_db"]
        values = data["log_power_db"] - 20*np.log10(250*250)
        beta, storms, names = data["positive_beta"], data["storms"], data["filenames"]
    table = np.genfromtxt(OUTPUT.with_name(OUTPUT.name+"_curves.csv"),
                          delimiter=",", names=True, dtype=None, encoding="utf-8",
                          filling_values=np.nan)
    provenance = json.loads(OUTPUT.with_name(OUTPUT.name+"_provenance.json").read_text())
    checks = {}
    for ci, component in enumerate(("u", "v")):
        eligible = np.isfinite(beta[:, ci])
        events = storms[eligible]
        ids, counts = np.unique(events, return_counts=True)
        count = dict(zip(ids, counts))
        weights = np.array([1/count[e] for e in events])
        rows = table[table["component"] == component]
        z = values[eligible, ci]
        for column, probability in (("observed_power_p25", .25),
                                    ("median_normalised_power", .5),
                                    ("observed_power_p75", .75)):
            quantile_db = 10*np.log10(rows[column])
            below = np.sum(weights[:, None]*(z < quantile_db[None, :]-1e-8), axis=0)
            through = np.sum(weights[:, None]*(z <= quantile_db[None, :]+1e-8), axis=0)
            assert np.all(below <= probability*weights.sum()+1e-8)
            assert np.all(through >= probability*weights.sum()-1e-8)
        assert np.all(np.diff(rows["wavelength_km"]) < 0)
        np.testing.assert_allclose(rows["frequency_cycles_per_km"]*rows["wavelength_km"], 1, atol=1e-15)
        np.testing.assert_array_equal(rows["displayed_bin"], rows["frequency_cycles_per_km"] <= .5)
        fit = rows["native_fit_bin"] == 1
        slope = np.polyfit(np.log(rows["wavelength_km"][fit]),
                           np.log(rows["median_beta_reference"][fit]), 1)[0]
        np.testing.assert_allclose(slope, provenance["components"][component]["median"], rtol=0, atol=1e-12)
        checks[component] = dict(all_bin_observed_p25_p50_p75_CDF_checks=True,
            wavelength_decreases_left_to_right=True, axial_nyquist_display_limit=True,
            reference_beta=float(slope), native_fit_bins=int(fit.sum()))

    reference_path = RAINFALL_PAPER / "workflows/illustrate_power_spectra.py"
    spec = importlib.util.spec_from_file_location("rainfall_spectral_reference", reference_path)
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    docs = {d["filename"]:str(d["_id"]) for d in
            bson.decode_all((SOURCE / "source_catalogue.bson").read_bytes())}
    comparisons = []
    for i in np.linspace(0, len(names)-1, 6, dtype=int):
        path = SOURCE / "fields" / (docs[names[i]]+".npz")
        checkpoint = json.loads((SOURCE / "checkpoints" / (docs[names[i]]+".json")).read_text())
        assert sha256(path.read_bytes()).hexdigest() == checkpoint["field_sha256"]
        with np.load(path, allow_pickle=False) as data:
            field = data["oflow"].astype(float)*.01
        for ci, component in enumerate(("u", "v")):
            if not np.isfinite(beta[i, ci]):
                continue
            frequency, power, _, total = reference.radial_spectrum(field[ci])
            np.testing.assert_allclose(frequency, 10**(x/10), atol=1e-15, rtol=0)
            np.testing.assert_allclose(total, 1, rtol=0, atol=1e-12)
            show = frequency <= .5
            expected = 10**(values[i, ci]/10)
            np.testing.assert_allclose(power[show], expected[show], rtol=1e-8, atol=1e-16)
            comparisons.append(dict(filename=str(names[i]), component=component,
                parseval_total=total, maximum_relative_difference=float(np.max(abs(power[show]/expected[show]-1)))))
    checks["rainfall_paper_parity"] = dict(source=str(reference_path),
        source_sha256=sha256(reference_path.read_bytes()).hexdigest(), comparisons=comparisons)
    im = Image.open(OUTPUT.with_suffix(".png")).convert("RGB")
    rgb = np.asarray(im)
    assert np.array_equal(rgb[:, :, 0], rgb[:, :, 1]) and np.array_equal(rgb[:, :, 0], rgb[:, :, 2])
    checks.update(greyscale_rgb_channels_identical=True, png_dimensions=list(im.size),
        all_archived_beta_maximum_error=json.loads((CACHE / "verification.json").read_text())["maximum_archived_beta_error"],
        plotted_curves_sha256=sha256(OUTPUT.with_name(OUTPUT.name+"_curves.csv").read_bytes()).hexdigest(),
        verification_script_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    OUTPUT.with_name(OUTPUT.name+"_validation.json").write_text(json.dumps(checks, indent=2)+"\n")
    print("All spectral quantile, normalisation, rainfall-paper parity and greyscale checks passed.")


if __name__ == "__main__":
    main()
