"""Finite-domain spectrum and sparse-reconstruction controls for Sydney velocities."""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import json
import shutil

import bson
import gridfs
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.signal.windows import tukey, hann
from pysteps_param import get_db
from pysteps_param.advection._kriging import OrdinaryKriging
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk
from pysteps_param.rain_stats_compute import power_spectrum_1D

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/dense_velocity_spectrum_controls_v1"
SOURCE = Path.home() / "data/alan/psteps_advect_data/runs/motion_reconstruction/syd_2025_matern_ok_motion_v1"
N, PARENT, MEMBERS = 250, 750, 16
BETAS = (2., 2.7, 3.4)
SEED = 20261204
WINDOWS = {"untapered": np.ones(N), "Tukey": tukey(N, .25), "Hann": hann(N)}
MODES = np.fft.fftfreq(N)
RADIUS = np.hypot(MODES[:, None], MODES[None, :])
EDGES = np.logspace(np.log10(1/(N//2)), np.log10(RADIUS[:N//2, :N//2].max()), N//2)
BIN = np.searchsorted(EDGES, RADIUS.ravel(), side="right") - 1
KEEP = (BIN >= 0) & (BIN < len(EDGES)-1)
COUNT = np.bincount(BIN[KEEP], minlength=len(EDGES)-1)
K = ((EDGES[1:]+EDGES[:-1])/2)[COUNT > 0]
FIT = (np.arange(len(K)) >= 2) & (10*np.log10(K) < -4)
AXIS = ((MODES[:, None] == 0) | (MODES[None, :] == 0)).ravel()
AXIS_BIN = np.bincount(BIN[KEEP], weights=AXIS[KEEP], minlength=len(COUNT))[COUNT > 0] > 0


def radial(power):
    sums = np.bincount(BIN[KEEP], weights=power.ravel()[KEEP], minlength=len(COUNT))
    return sums[COUNT > 0] / COUNT[COUNT > 0]


def geometries(manifest):
    path = OUT / "geometries.npz"
    if path.exists():
        return
    raw = (SOURCE / "source_catalogue.bson").read_bytes()
    assert sha256(raw).hexdigest() == manifest["source_catalogue_sha256"]
    docs = sorted((d for d in bson.decode_all(raw) if d["status"] == "data"),
                  key=lambda d: (d["metadata"]["sparse_counts"]["accepted"], d["filename"]))
    db = get_db(target_db="BOM").client.BOM_advection
    fs = gridfs.GridFS(db, collection="sparse_oflow")
    rng = np.random.default_rng(SEED)
    positions, metadata = {}, []
    for label, q in [("low", .1), ("middle", .5), ("high", .9)]:
        group = []
        indices = rng.choice(np.arange(int((q-.025)*len(docs)), int((q+.025)*len(docs))), 32, replace=False)
        for idx in indices:
            doc = docs[idx]
            ref = doc["metadata"]["research_reference"]
            pair = db.pairs.find_one({"_id": ref["pair_id"]})
            payload = fs.get(pair["payload_id"]).read()
            assert sha256(payload).hexdigest() == ref["payload_sha256"]
            with np.load(BytesIO(payload)) as data:
                xy = data["xy"][~data["outlier_mask"]]
            assert np.all((xy >= 0) & (xy <= N-1))
            occupied = len(np.unique((xy // 25).astype(int), axis=0))
            group.append((occupied, doc["filename"], xy, ref["payload_sha256"]))
        group.sort(key=lambda entry: entry[:2])
        for name, j in [("compact", 3), ("spread", 28)]:
            cells, filename, xy, digest = group[j]
            key = label + "_" + name
            positions[key] = xy
            metadata.append(dict(geometry=key, filename=filename, n=len(xy), occupied_cells=cells,
                                 source_sha256=digest))
    pd.DataFrame(metadata).to_csv(OUT / "geometries.csv", index=False)
    np.savez(path, **positions)


def parents(beta, index):
    f = np.fft.fftfreq(PARENT)
    radius = np.hypot(f[:, None], f[None, :])
    radius[0, 0] = np.inf
    psd = radius**-beta
    psd /= psd.mean()
    fields = []
    for member in range(MEMBERS):
        rng = np.random.default_rng([SEED, index, member])
        white = rng.normal(size=radius.shape)
        field = np.fft.ifft2(np.fft.fft2(white)*np.sqrt(psd)).real
        fields.append(field[N:2*N, N:2*N])
    # Expected parent power density evaluated at the actual crop Fourier modes.
    target = np.zeros_like(RADIUS)
    np.power(RADIUS, -beta, where=RADIUS > 0, out=target)
    return np.array(fields), radial(target/(radius**-beta).mean())/N**2


def analyse(fields, target, beta, geometry, verify=False):
    spectra, records = [], []
    for i, field in enumerate(fields):
        for name, taper in WINDOWS.items():
            w = np.outer(taper, taper)
            signal = w*(field-(field*w).sum()/w.sum())
            plane = abs(np.fft.fft2(signal))**2 / (N**4 * np.mean(w**2))
            np.testing.assert_allclose(plane.sum(), (signal**2).sum()/(w**2).sum())
            p = radial(plane)
            if verify and i == 0 and name == "untapered":
                ds, _ = power_spectrum_1D(field/field.std())
                np.testing.assert_allclose(10**(ds.psd.values/10)/N**4, p/field.var(), rtol=1e-8)
            x, y = np.log10(K), 10*np.log10(p)
            residual = y[1:-1] - (y[:-2] + (y[2:]-y[:-2])*(x[1:-1]-x[:-2])/(x[2:]-x[:-2]))
            mid = AXIS_BIN[1:-1] & (1/K[1:-1] >= 10) & (1/K[1:-1] <= 50)
            row = dict(beta=beta, member=i, geometry=geometry, window=name, variance=field.var(),
                       peak_db=np.median(residual[mid]), fit_beta=-np.polyfit(x[FIT], y[FIT]/10, 1)[0])
            records.append(row)
            spectra.append(p)
    return pd.DataFrame(records), np.array(spectra)


def run():
    OUT.mkdir(exist_ok=True)
    manifest = json.loads((SOURCE/"manifest.json").read_text())
    geometries(manifest)
    settings = manifest["interpolation"].copy()
    chunk = settings.pop("chunk_size")
    yy, xx = np.indices((N, N))
    grid = np.column_stack([xx.ravel(), yy.ravel()])
    for index, beta in enumerate(BETAS):
        crops, target = parents(beta, index)
        metrics, powers = [], []
        with np.load(OUT/"geometries.npz") as inventory:
            for key in ["crop", *inventory.files]:
                if key == "crop":
                    fields = crops
                else:
                    xy = inventory[key]
                    samples = np.array([map_coordinates(z, xy[:, ::-1].T, order=1) for z in crops]).T
                    model = OrdinaryKriging.fit(xy, samples, **settings)
                    predicted, _ = model.predict(grid, chunk_size=chunk)
                    fields = predicted.T.reshape(MEMBERS, N, N)
                    check = interpolate_accepted_lk(xy, samples[:, :2], (N, N),
                              pixel_size_metres=1000., **manifest["interpolation"])
                    np.testing.assert_allclose(check, fields[:2], atol=1e-10)
                rows, spectra = analyse(fields, target, beta, key, verify=True)
                metrics.append(rows)
                powers.append(spectra)
        pd.concat(metrics).to_csv(OUT/f"metrics_{beta}.csv", index=False)
        np.savez_compressed(OUT/f"spectra_{beta}.npz", power=np.vstack(powers), target=target,
                            k=K, count=COUNT[COUNT>0], fit=FIT)
        print("Completed", beta, flush=True)
    shutil.copyfile(__file__, OUT/"experiment_source.py")
    shutil.copyfile(SOURCE/"manifest.json", OUT/"source_manifest.json")


if __name__ == "__main__":
    run()
