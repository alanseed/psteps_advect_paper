"""Bounded interpolation audit; reads observations, writes a new local report.

Compare the production implementation with an independent augmented-system
solve using direct Bessel evaluation, and probe lookup, coordinate and chunk
invariance. Keep production data and publication artifacts unchanged.
"""
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import bson
import gridfs
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import gamma, kv
from scipy.ndimage import map_coordinates

from pysteps_param import get_db
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk
from pysteps_param.rain_stats_compute import power_spectrum_1D

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path.home()/"data/alan/psteps_advect_data/runs/motion_reconstruction/syd_2025_matern_ok_motion_v1"


def correlation(distance, settings):
    z = np.sqrt(2*settings["smoothness"])*distance/settings["scale_km"]
    result = np.ones_like(z)
    positive = z > 0
    result[positive] = (2**(1-settings["smoothness"])/gamma(settings["smoothness"])
                        * z[positive]**settings["smoothness"]*kv(settings["smoothness"], z[positive]))
    return result


def independent(xy, values, shape, settings):
    covariance = correlation(cdist(xy, xy), settings)
    covariance += np.eye(len(xy))*(settings["nugget_to_sill_ratio"]+settings["diagonal_jitter"])
    system = np.block([[covariance, np.ones((len(xy), 1))],
                       [np.ones((1, len(xy))), np.zeros((1, 1))]])
    solution = np.linalg.solve(system, np.vstack([values, np.zeros((1, 2))]))
    yy, xx = np.indices(shape)
    targets = np.column_stack([xx.ravel(), yy.ravel()])
    result = np.empty((len(targets), 2))
    for start in range(0, len(targets), 4096):
        stop = min(start+4096, len(targets))
        result[start:stop] = correlation(cdist(targets[start:stop], xy), settings)@solution[:-1]+solution[-1]
    return result.T.reshape(2, *shape), float(np.max(abs(solution[:-1].sum(0))))


def spectral_diagnostics(field):
    n = field.shape[-1]
    f = np.fft.fftfreq(n)
    radius = np.hypot(f[:, None], f[None, :])
    axis = (f[:, None] == 0) | (f[None, :] == 0)
    band = (radius >= 1/50) & (radius <= 1/10)
    records = []
    for z in field:
        centred = z-z.mean()
        power = abs(np.fft.fft2(centred))**2
        ds, model = power_spectrum_1D(z)
        k = 10**(ds.psd_bins.values/10)
        x = ds.psd_bins.values
        p = ds.psd.values
        half = n//2
        edges = np.logspace(np.log10(1/half),np.log10(radius[:half,:half].max()),half)
        has_axis = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            mask = (radius >= lo)&(radius < hi)
            if mask.any():
                has_axis.append(bool((mask&axis).any()))
        has_axis = np.array(has_axis)
        residual = p[1:-1]-(p[:-2]+(p[2:]-p[:-2])*(x[1:-1]-x[:-2])/(x[2:]-x[:-2]))
        middle = (1/k[1:-1] >= 10)&(1/k[1:-1] <= 50)
        jumps = np.r_[z[0]-z[-1], z[:,0]-z[:,-1]]
        steps = np.r_[np.diff(z,axis=0).ravel(),np.diff(z,axis=1).ravel()]
        records.append(dict(positive_beta=-model["beta_1"],
            axis_power_share_10_50km=float(power[band&axis].sum()/power[band].sum()),
            axis_mode_fraction_10_50km=float((band&axis).sum()/band.sum()),
            median_axis_bin_local_peak_db=float(np.median(residual[middle&has_axis[1:-1]])),
            median_nonaxis_bin_local_peak_db=float(np.median(residual[middle&~has_axis[1:-1]])),
            opposite_edge_jump_to_adjacent_step_rms=float(np.sqrt(np.mean(jumps**2)/np.mean(steps**2)))))
    return records


def main():
    output = ROOT/"results"/("motion_interpolation_audit_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"))
    output.mkdir(parents=True, exist_ok=False)
    manifest = json.loads((SOURCE/"manifest.json").read_text())
    settings = manifest["interpolation"]
    catalogue = (SOURCE/"source_catalogue.bson").read_bytes()
    assert sha256(catalogue).hexdigest() == manifest["source_catalogue_sha256"]
    docs = sorted((d for d in bson.decode_all(catalogue) if d["status"] == "data"),
                  key=lambda d:(d["metadata"]["sparse_counts"]["accepted"],d["filename"]))
    chosen = [docs[round(q*(len(docs)-1))] for q in (.25, .5, .9)]
    db = get_db(target_db="BOM")
    fs = gridfs.GridFS(db.client.BOM_advection, collection="sparse_oflow")
    report = dict(created_utc=datetime.now(timezone.utc).isoformat(), settings=settings,
        selection="accepted-count quantiles .25, .5, .9; no outcome selection",
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(), cases=[])
    rng = np.random.default_rng(2026112901)
    for ci, doc in enumerate(chosen):
        ref = doc["metadata"]["research_reference"]
        pair = db.client.BOM_advection.pairs.find_one({"_id":ref["pair_id"]})
        raw = fs.get(pair["payload_id"]).read()
        assert sha256(raw).hexdigest() == ref["payload_sha256"]
        with np.load(BytesIO(raw), allow_pickle=False) as arrays:
            keep = ~arrays["outlier_mask"]
            xy, values = arrays["xy"][keep], arrays["velocity_m_s"][keep]
        key = str(doc["_id"])
        payload = (SOURCE/"fields"/(key+".npz")).read_bytes()
        checkpoint = json.loads((SOURCE/"checkpoints"/(key+".json")).read_text())
        assert sha256(payload).hexdigest() == checkpoint["field_sha256"]
        with np.load(BytesIO(payload), allow_pickle=False) as arrays:
            stored = arrays["oflow"].astype(float)*.01
        print("Auditing",doc["filename"],len(xy),"accepted vectors",flush=True)
        production = interpolate_accepted_lk(xy,values,(250,250),pixel_size_metres=1000.,**settings)
        changed_settings = dict(settings, lookup_step_km=None)
        direct = interpolate_accepted_lk(xy,values,(250,250),pixel_size_metres=1000.,**changed_settings)
        expected, zero_sum = independent(xy,values,(250,250),settings)
        np.testing.assert_allclose(direct,expected,atol=1e-10,rtol=0)
        np.testing.assert_allclose(production,stored,atol=.00500001,rtol=0)
        perm = rng.permutation(len(xy))
        permuted = interpolate_accepted_lk(xy[perm],values[perm],(250,250),pixel_size_metres=1000.,**settings)
        np.testing.assert_allclose(production,permuted,atol=1e-10,rtol=0)
        transpose = interpolate_accepted_lk(xy[:,::-1],values,(250,250),pixel_size_metres=1000.,**settings)
        np.testing.assert_allclose(production,transpose.transpose(0,2,1),atol=1e-10,rtol=0)
        chunked = interpolate_accepted_lk(xy,values,(250,250),pixel_size_metres=1000.,**dict(settings,chunk_size=997))
        np.testing.assert_allclose(production,chunked,atol=1e-10,rtol=0)
        case = dict(filename=doc["filename"], accepted=len(xy),
            stored_vs_production_max_error_m_s=float(np.max(abs(stored-production))),
            independent_direct_vs_production_direct_max_error_m_s=float(np.max(abs(direct-expected))),
            lookup_vs_direct_max_error_m_s=float(np.max(abs(production-direct))),
            lookup_vs_direct_relative_rms=float(np.sqrt(np.mean((production-direct)**2))/np.std(direct)),
            permutation_max_error_m_s=float(np.max(abs(production-permuted))),
            transpose_max_error_m_s=float(np.max(abs(production-transpose.transpose(0,2,1)))),
            chunk_size_max_error_m_s=float(np.max(abs(production-chunked))),
            independent_coefficient_sum_error=zero_sum,
            production_spectra=spectral_diagnostics(production),
            independent_direct_spectra=spectral_diagnostics(expected),
            packed_spectra=spectral_diagnostics(stored))
        report["cases"].append(case)
        if ci == 1:
            # A known periodic dense field and observations sampled at actual LK locations.
            f = np.fft.fftfreq(250)
            radius = np.hypot(f[:,None],f[None,:]); radius[0,0]=np.inf
            truth = np.fft.ifft2(np.fft.fft2(rng.normal(size=(2,250,250)))*radius**(-2.7/2)).real
            truth = (truth-truth.mean(axis=(1,2),keepdims=True))/truth.std(axis=(1,2),keepdims=True)
            sampled = np.column_stack([map_coordinates(z,xy[:,::-1].T,order=1,mode="nearest") for z in truth])
            recovered = interpolate_accepted_lk(xy,sampled,(250,250),pixel_size_metres=1000.,**settings)
            independent_recovered, _ = independent(xy,sampled,(250,250),settings)
            report["known_periodic_truth_control"] = dict(
                truth=spectral_diagnostics(truth), reconstruction=spectral_diagnostics(recovered),
                independent_direct_reconstruction=spectral_diagnostics(independent_recovered),
                independent_vs_production_max_error=float(np.max(abs(independent_recovered-recovered))))
            np.savez_compressed(output/"known_truth_control.npz",truth=truth,reconstructed=recovered)
        (output/"report.json").write_text(json.dumps(report,indent=2)+"\n")
        print("Completed",doc["filename"],flush=True)
    # Constant-vector control on a rectangular lattice probes row/column handling.
    xy = np.array([[0.,0.],[29.,0.],[0.,19.],[29.,19.],[11.,8.]])
    constant = interpolate_accepted_lk(xy,np.tile([3.,-2.],(len(xy),1)),(20,30),pixel_size_metres=1000.,**settings)
    np.testing.assert_allclose(constant,np.broadcast_to(np.array([3.,-2.])[:,None,None],(2,20,30)),atol=1e-12)
    report["constant_rectangular_grid_control_passed"] = True
    report["status"] = "complete"
    (output/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    (output/"audit_source.py").write_bytes(Path(__file__).read_bytes())
    print("Completed audit:",output,flush=True)


if __name__ == "__main__":
    main()
