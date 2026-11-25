"""Versioned E1 metadata from frozen sparse LK, rainfall and global translation."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
import fcntl
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import inspect
import json
import multiprocessing
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.stats import rankdata

from .cases_io import ResearchStore, atomic_json, canonical, digest
from .feature_support import domain_geometry, occupancy, describe, SCALES_KM, _load_locations
from .provenance import ensure_writable

ROOT = Path.home()/"data/alan/psteps_advect_data/runs/paper/event_characterisation"
DEFAULT_RUN = "syd_2025_characterisation_v1"
GLOBAL_SETTINGS = dict(maximum_displacement_pixels=20., coarse_factor=4,
                       minimum_pixels=1000, maximum_iterations=80)
GLOBAL_GATE = dict(correlation_minimum=.5, boundary_fraction=.95)
RAIN_KEYS = ("rain_fraction", "ordinary_mean_db", "ordinary_stdev_db", "latent_mean_db",
             "latent_stdev_db", "mean_rain_mm_h", "stdev_rain_mm_h", "max_rain_mm_h", "beta_1", "beta_2")
COLLECTIONS = ("characterisation_runs", "advection_characterisation", "event_characterisation")
_WORKER = None


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def moments(velocity):
    """Unknown spatial variability is distinct from zero spatial variability."""
    v = np.asarray(velocity, float)
    if v.ndim != 2 or v.shape[1] != 2 or not np.isfinite(v).all():
        raise ValueError("Invalid accepted velocity array")
    result = dict(status="no_vectors", n=len(v), mean_u=None, mean_v=None,
                  sd_u=None, sd_v=None, cov_uv=None, corr_uv=None,
                  median_u=None, median_v=None, mad_sd_u=None, mad_sd_v=None)
    if not len(v):
        return result
    means, med = v.mean(0), np.median(v, axis=0)
    result.update(status="insufficient_variability_support" if len(v) == 1 else "available",
                  mean_u=means[0], mean_v=means[1], median_u=med[0], median_v=med[1])
    if len(v) > 1:
        sd = v.std(0, ddof=0)
        sd[np.ptp(v, axis=0) == 0] = 0
        cov = np.mean((v[:, 0]-means[0])*(v[:, 1]-means[1]))
        if np.any(sd == 0):
            cov = 0.
        mad = 1.482602218505602*np.median(abs(v-med), axis=0)
        result.update(sd_u=sd[0], sd_v=sd[1], cov_uv=cov,
                      corr_uv=cov/(sd[0]*sd[1]) if np.all(sd > 0) else None,
                      mad_sd_u=mad[0], mad_sd_v=mad[1])
    return clean(result)


def global_metadata(result, interval_seconds, pixel_metres):
    if not np.isfinite(interval_seconds) or interval_seconds <= 0:
        raise ValueError("Non-positive actual source interval")
    displacement = np.asarray(result.displacement_xy_pixels, float)
    success = bool(result.success and displacement.shape == (2,) and
                   np.isfinite(displacement).all() and np.isfinite(result.correlation))
    credible = bool(success and result.correlation >= GLOBAL_GATE["correlation_minimum"] and
                    np.all(abs(displacement) < GLOBAL_GATE["boundary_fraction"]*
                           GLOBAL_SETTINGS["maximum_displacement_pixels"]))
    velocity = displacement*pixel_metres/interval_seconds if success else [None, None]
    return clean(dict(status="available" if credible else "not_credible" if success else "unavailable",
                      success=success, credible=credible, u=velocity[0], v=velocity[1],
                      displacement_xy_pixels=displacement, correlation=result.correlation,
                      valid_pixels=result.valid_pixels, evaluations=result.evaluations,
                      elapsed_seconds=result.elapsed_seconds, message=result.message))


def disagreement(v, global_motion):
    result = dict(mean_u_minus_global=None, mean_v_minus_global=None, rms_departure_m_s=None)
    if len(v) and global_motion["credible"]:
        d = np.asarray(v)-[global_motion["u"], global_motion["v"]]
        result.update(mean_u_minus_global=float(d[:, 0].mean()), mean_v_minus_global=float(d[:, 1].mean()),
                      rms_departure_m_s=float(np.sqrt(np.mean(np.sum(d*d, axis=1)))))
    return result


def document_checksum(doc):
    return digest({k: v for k, v in doc.items() if k != "document_sha256"})


def freeze_document(doc):
    doc = clean(doc)
    doc["document_sha256"] = document_checksum(doc)
    return doc


def verify_document(doc):
    if doc.get("document_sha256") != document_checksum(doc):
        raise ValueError("Derived document checksum mismatch")


def publish(collection, doc):
    """Insert once; a resumed completed document must be identical."""
    verify_document(doc)
    previous = collection.find_one({"_id": doc["_id"]})
    if previous is not None:
        verify_document(previous)
        if previous["document_sha256"] != doc["document_sha256"]:
            raise ValueError("Immutable document conflicts with existing result")
        return False
    collection.insert_one(doc)
    return True


def _worker_init(database, manifest):
    global _WORKER
    from pysteps_param import get_db
    from pysteps_param_bom_cases.event_lk import FieldCache
    db = get_db(target_db=database)
    _WORKER = (ResearchStore(db), FieldCache(db.client[manifest["source_database"]], manifest["product"]), manifest)


def process_chunk(jobs):
    """Workers read inputs only; the coordinator owns all database publication."""
    from pysteps_param.advection._global_translation import estimate_global_translation
    store, load, manifest = _WORKER
    domain = manifest["domain"]
    geometry = domain_geometry(domain)
    results = []
    for pair, rainfall, run_id in jobs:
        doc = dict(_id=digest([run_id, str(pair["_id"])]), run_id=run_id,
                   source_lk_run=pair["run_id"], source_pair_id=pair["_id"],
                   source_pair_sha256=digest(pair), source_payload_id=pair.get("payload_id"),
                   source_payload_sha256=pair.get("payload_sha256"), storm_id=pair["storm_id"],
                   storm_generation=manifest["storm_generation"], domain=domain["name"],
                   product=manifest["product"]["product"], valid_time=pair["valid_time"],
                   nominal_previous_time=pair["valid_time"]-timedelta(seconds=pair["nominal_interval_seconds"]),
                   actual_times=pair.get("actual_times"), actual_interval_seconds=pair.get("actual_interval_seconds"),
                   source_outcome=pair["outcome"], status="complete",
                   counts=pair.get("counts"), rejected_fraction=None,
                   rainfall_parameter_id=rainfall["_id"], rainfall_parameter_run=rainfall["run_id"],
                   rainfall_parameter_sha256=digest(rainfall),
                   rainfall={k: rainfall.get(k) for k in RAIN_KEYS},
                   rainfall_spectrum_status=rainfall.get("spectrum", {}).get("status"))
        if pair["outcome"] == "unavailable":
            doc.update(lk={**moments(np.empty((0, 2))), "status": "unavailable", "n": None},
                       support_status="unavailable", support=None, occupancy_10km=None,
                       global_motion=dict(status="unavailable_input", success=False, credible=False,
                                          u=None, v=None, correlation=None),
                       local_global=disagreement([], {"credible": False}))
        else:
            if pair["outcome"] not in ("vectors", "no_features", "no_tracks", "all_rejected"):
                raise ValueError("Unexpected source pair outcome")
            locations = _load_locations(store, pair, domain)
            raw = store.fs.get(pair["payload_id"]).read()
            if sha256(raw).hexdigest() != pair["payload_sha256"]:
                raise ValueError("Source payload changed during read")
            with np.load(BytesIO(raw), allow_pickle=False) as arrays:
                velocity = arrays["velocity_m_s"][~arrays["outlier_mask"]].copy()
            if velocity.shape != (len(locations), 2):
                raise ValueError("Velocity/location inventory mismatch")
            counts = pair["counts"]
            doc["rejected_fraction"] = counts["rejected_outlier"]/counts["tracked"] if counts["tracked"] else None
            _, previous = load(pair["inputs"]["previous"])
            _, current = load(pair["inputs"]["current"])
            if previous.shape != (domain["n_rows"], domain["n_cols"]) or current.shape != previous.shape:
                raise ValueError("Source rainfall shape differs from manifest")
            g = global_metadata(estimate_global_translation(previous, current, **GLOBAL_SETTINGS),
                                pair["actual_interval_seconds"], domain["p_size"])
            support = occupancy(locations, geometry["size_km"])
            doc.update(lk=moments(velocity), support_status="available", support=support,
                       occupancy_10km=support["10"]["fraction"], global_motion=g,
                       local_global=disagreement(velocity, g))
        results.append(freeze_document(doc))
    return results


def scalar_values(doc):
    values = {"n_accepted": doc["lk"]["n"], "rejected_fraction": doc["rejected_fraction"],
              "occupancy_10km": doc["occupancy_10km"]}
    values.update({"lk_"+k: v for k, v in doc["lk"].items() if k not in ("status", "n")})
    values.update({"global_"+k: doc["global_motion"].get(k) if doc["global_motion"]["credible"] else None
                   for k in ("u", "v", "correlation")})
    values.update(doc["local_global"])
    values.update({"rain_"+k: v for k, v in doc["rainfall"].items()})
    if doc["lk"]["mean_u"] is not None:
        values["lk_mean_speed"] = float(np.hypot(doc["lk"]["mean_u"], doc["lk"]["mean_v"]))
    if doc["lk"]["sd_u"] is not None:
        values["lk_spatial_amplitude"] = float(np.hypot(doc["lk"]["sd_u"], doc["lk"]["sd_v"]))
    if doc["global_motion"]["credible"]:
        values["global_speed"] = float(np.hypot(doc["global_motion"]["u"], doc["global_motion"]["v"]))
    for b in SCALES_KM:
        values[f"occupancy_{b}km"] = doc["support"][str(b)]["fraction"] if doc["support"] else None
    return values


def persistence(docs, keys=("lk_mean_u", "lk_mean_v", "global_u", "global_v", "occupancy_10km")):
    by_time = {d["valid_time"]: scalar_values(d) for d in docs}
    result = {}
    for key in keys:
        result[key] = {}
        for minutes in (5, 15, 30, 60):
            pairs = [(v[key], by_time[t+timedelta(minutes=minutes)][key]) for t, v in by_time.items()
                     if t+timedelta(minutes=minutes) in by_time and v.get(key) is not None
                     and by_time[t+timedelta(minutes=minutes)].get(key) is not None]
            a = np.asarray(pairs, float).reshape(-1, 2)
            corr = None
            if len(a) >= 10 and np.all(np.ptp(a, axis=0) > 0):
                corr = float(np.corrcoef(a.T)[0, 1])
            result[key][str(minutes)] = dict(n=len(a), correlation=corr)
    return result


def summarize_event(docs, storm, run_id, split):
    values = [scalar_values(d) for d in docs]
    keys = sorted(set().union(*(v.keys() for v in values)))
    return dict(_id=digest([run_id, str(storm["_id"])]), run_id=run_id, storm_id=str(storm["_id"]),
                storm_generation=storm["generation_id"], start=storm["start"], end=storm["end"],
                span_hours=(storm["end"]-storm["start"]).total_seconds()/3600,
                split=split, pairs=len(docs),
                source_outcomes=dict(Counter(d["source_outcome"] for d in docs)),
                global_outcomes=dict(Counter(d["global_motion"]["status"] for d in docs)),
                zero_features=sum(d["lk"]["n"] == 0 for d in docs),
                statistics={k: describe(v.get(k) for v in values) for k in keys},
                persistence=persistence(docs), source_documents_sha256=digest([d["document_sha256"] for d in docs]))


def stratify(events):
    """Equal-event midrank terciles; tied values never split into different bins."""
    keys = ("rain_rain_fraction", "rain_ordinary_stdev_db", "n_accepted", "occupancy_10km",
            "lk_spatial_amplitude", "global_speed")
    boundaries = {}
    for key in keys:
        valid = [e for e in events if e["statistics"].get(key, {}).get("median") is not None]
        vals = [e["statistics"][key]["median"] for e in valid]
        if not vals:
            continue
        rank = (rankdata(vals, method="average")-.5)/len(vals)
        boundaries[key] = dict(n=len(vals), quantiles=np.quantile(vals, [1/3, 2/3]).tolist(),
                               rule="midrank_fraction; terciles <1/3, <2/3, otherwise upper")
        for e, r in zip(valid, rank):
            e.setdefault("strata", {})[key] = dict(midrank_fraction=float(r), tercile=min(2, int(r*3))+1)
    candidates = []
    for tercile in (1, 2, 3):
        for split, quantile in (("development", .25), ("descriptive_holdout", .75)):
            pool = [e for e in events if e["split"] == split and
                    e.get("strata", {}).get("rain_rain_fraction", {}).get("tercile") == tercile
                    and e["statistics"]["rain_ordinary_stdev_db"]["median"] is not None]
            if pool:
                target = np.quantile([e["statistics"]["rain_ordinary_stdev_db"]["median"] for e in pool], quantile)
                pick = min(pool, key=lambda e: (abs(e["statistics"]["rain_ordinary_stdev_db"]["median"]-target), e["storm_id"]))
                candidates.append(dict(storm_id=pick["storm_id"], war_tercile=tercile, split=split,
                                       texture_target_quantile=quantile))
    return boundaries, candidates


def inventory(db, lk_run, fields_run, pilot):
    run = db.runs.find_one({"_id": lk_run})
    field_run = db.field_parameter_runs.find_one({"_id": fields_run})
    if run is None or field_run is None or any(r["status"] != "complete" for r in (run, field_run)):
        raise ValueError("Completed LK and field-parameter runs required")
    if digest(run["manifest"]) != run["manifest_sha256"] or digest(field_run["manifest"]) != field_run["manifest_sha256"]:
        raise ValueError("Source manifest checksum mismatch")
    if field_run["manifest"]["source_lk_run"] != lk_run:
        raise ValueError("Rainfall parameters refer to another LK run")
    pairs = list(db.pairs.find({"run_id": lk_run}).sort([("storm_id", 1), ("valid_time", 1)]))
    if len(pairs) != run["pairs"] or dict(Counter(p["outcome"] for p in pairs)) != run["outcomes"]:
        raise ValueError("Incomplete source pair population")
    if len({(p["storm_id"], p["valid_time"]) for p in pairs}) != len(pairs):
        raise ValueError("Duplicate source pair identity")
    if pilot:
        available = [p for p in pairs if p["outcome"] == "vectors"]
        selected = [available[i] for i in np.linspace(0, len(available)-1, 24).astype(int)]
        selected += [p for p in available if p["counts"]["accepted"] < 2]
        selected += [p for p in pairs if p["outcome"] == "unavailable"][:1]
        selected_ids = {p["_id"] for p in selected}
        pairs = [p for p in pairs if p["_id"] in selected_ids]
    fields = {(f["storm_id"], f["valid_time"]): f for f in db.field_parameters.find({"run_id": fields_run})}
    jobs = []
    for pair in pairs:
        f = fields.get((pair["storm_id"], pair["valid_time"]))
        if f is None or f["status"] != "data" or digest(f["source"]) != digest(pair["inputs"]["current"]):
            raise ValueError("Missing, invalid or mismatched rainfall-parameter link")
        jobs.append((pair, f))
    source = db.client[run["manifest"]["source_database"]]
    storms = {str(s["_id"]): s for s in source.storms.find({"generation_id": run["manifest"]["storm_generation"]})}
    if set(storms) != set(run["manifest"]["storm_ids"]):
        raise ValueError("Source storm population changed")
    return run, field_run, jobs, storms


def _software():
    from pysteps_param.advection import _global_translation
    from pysteps_param_bom_cases import event_lk
    paths = [Path(__file__), Path(inspect.getfile(_global_translation)), Path(inspect.getfile(event_lk)),
             Path(inspect.getfile(occupancy))]
    return {str(p): sha256(p.read_bytes()).hexdigest() for p in paths}


def _indexes(db):
    db.advection_characterisation.create_index([("run_id", 1), ("source_pair_id", 1)], unique=True)
    db.advection_characterisation.create_index([("run_id", 1), ("storm_id", 1), ("valid_time", 1)], unique=True)
    for field in ("occupancy_10km", "counts.accepted", "global_motion.credible"):
        db.advection_characterisation.create_index([("run_id", 1), (field, 1)])
    db.event_characterisation.create_index([("run_id", 1), ("storm_id", 1)], unique=True)


def run_study(db, run_id, out, *, workers=8, pilot=False, resume=False):
    from pysteps_param_bom_cases.event_lk import CATALOGUE_PROJECTION, file_identity
    out = Path(out)
    ensure_writable(out)
    if db.client.address[0] not in ("localhost", "127.0.0.1", "::1"):
        raise ValueError("Expected local research database")
    source_run, field_run, jobs, storms = inventory(db, "syd_2025_fixed_lk_v1", "syd_2025_fields_v1", pilot)
    manifest = dict(schema_version=1, method="event_characterisation_v1", pilot=pilot,
                    source_lk_run=source_run["_id"], source_lk_manifest_sha256=source_run["manifest_sha256"],
                    field_parameter_run=field_run["_id"], field_parameter_manifest_sha256=field_run["manifest_sha256"],
                    storm_generation=source_run["manifest"]["storm_generation"],
                    input_snapshot_sha256=digest([[str(p["_id"]), digest(p), digest(f)] for p, f in jobs]),
                    pair_count=len(jobs), storm_ids=sorted({p["storm_id"] for p, _ in jobs}),
                    domain=source_run["manifest"]["domain"], product=source_run["manifest"]["product"],
                    geometry=domain_geometry(source_run["manifest"]["domain"]),
                    units=dict(velocity="m/s", covariance="m2/s2", coordinates="projected_x_y"),
                    moments="accepted_source_features; ddof=0; singleton variability undefined",
                    support_scales_km=SCALES_KM, primary_support_scale_km=10,
                    global_settings=GLOBAL_SETTINGS, global_gate=GLOBAL_GATE,
                    temporal_lags_minutes=[5, 15, 30, 60], temporal_minimum_pairs=10,
                    split="SHA256(storm_id), first 21 descriptive_holdout; remainder development",
                    software_sha256=_software(), packages={p: version(p) for p in ("numpy", "scipy", "pymongo", "pysteps-param")})
    signature = digest(manifest)
    previous = db.characterisation_runs.find_one({"_id": run_id})
    if previous is not None and (not resume or previous["manifest_sha256"] != signature):
        raise ValueError("Run exists or identity changed; resume identical inputs/code or use a new ID")
    if out.exists() and not resume:
        raise ValueError("Archive exists; use --resume or a new ID/path")
    out.mkdir(parents=True, exist_ok=True)
    with (out/"coordinator.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (out/"verification.json").exists():
            old_checks = json.loads((out/"verification.json").read_text())
            for name, checksum in old_checks["files"].items():
                if sha256((out/name).read_bytes()).hexdigest() != checksum:
                    raise ValueError("Completed external archive checksum mismatch")
        if previous is None:
            _indexes(db)
            db.characterisation_runs.insert_one(dict(_id=run_id, manifest=clean(manifest),
                 manifest_sha256=signature, status="running", created_at=datetime.now(timezone.utc)))
            atomic_json(out/"experiment.json", manifest)
            atomic_json(out/"input_snapshot.json", [[str(p["_id"]), digest(p), digest(f)] for p, f in jobs])
            shutil.copy2(__file__, out/"event_characterisation_source.py")
            for path in manifest["software_sha256"]:
                shutil.copy2(path, out/("source_"+Path(path).name))
        elif json.loads((out/"experiment.json").read_text()) != json.loads(canonical(manifest)):
            raise ValueError("External archive does not match database manifest")
        completed = {d["source_pair_id"]: d for d in db.advection_characterisation.find({"run_id": run_id})}
        expected_ids = {p["_id"] for p, _ in jobs}
        if not set(completed).issubset(expected_ids):
            raise ValueError("Unexpected completed source pair")
        todo = []
        source_db = db.client[source_run["manifest"]["source_database"]]
        for p, f in jobs:
            old = completed.get(p["_id"])
            if old:
                verify_document(old)
                if old["source_pair_sha256"] != digest(p) or old["rainfall_parameter_sha256"] != digest(f):
                    raise ValueError("Completed pair source changed")
            else:
                if previous and previous["status"] == "complete":
                    raise ValueError("Completed run has missing records")
                todo.append((p, f, run_id))
        started = time.monotonic()
        # Bounded chunks retain adjacent-field cache reuse without huge worker results.
        chunks = [todo[i:i+48] for i in range(0, len(todo), 48)]
        if chunks:
            with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn"),
                 initializer=_worker_init, initargs=(db.name, source_run["manifest"])) as pool:
                futures = [pool.submit(process_chunk, c) for c in chunks]
                count = len(completed)
                for future in as_completed(futures):
                    for doc in future.result():
                        publish(db.advection_characterisation, doc)
                        count += 1
                    print(canonical(dict(processed=count, total=len(jobs), elapsed_seconds=round(time.monotonic()-started, 1))), flush=True)
        docs = list(db.advection_characterisation.find({"run_id": run_id}).sort([("storm_id", 1), ("valid_time", 1)]))
        if len(docs) != len(jobs):
            raise ValueError("Derived pair count mismatch")
        by_id = {d["source_pair_id"]: d for d in docs}
        # Read-back validation includes source snapshots and current catalogue identity.
        checked = set()
        for p, f in jobs:
            d = by_id[p["_id"]]
            verify_document(d)
            if d["source_pair_sha256"] != digest(p) or d["rainfall_parameter_sha256"] != digest(f):
                raise ValueError("Read-back source-link mismatch")
            for field in p["inputs"].values():
                if field and field["filename"] not in checked:
                    live = source_db.field_catalogue.find_one({"filename": field["filename"]}, CATALOGUE_PROJECTION)
                    if digest(file_identity(live)) != digest(field):
                        raise ValueError("Source rainfall catalogue changed")
                    checked.add(field["filename"])
        # Ensure the immutable upstream publications still match the start snapshots.
        if digest(db.runs.find_one({"_id": source_run["_id"]})) != digest(source_run):
            raise ValueError("LK source run changed during processing")
        if digest(db.field_parameter_runs.find_one({"_id": field_run["_id"]})) != digest(field_run):
            raise ValueError("Field source run changed during processing")
        _, _, live_jobs, _ = inventory(db, source_run["_id"], field_run["_id"], pilot)
        if digest([[str(p["_id"]), digest(p), digest(f)] for p, f in live_jobs]) != manifest["input_snapshot_sha256"]:
            raise ValueError("Source pair/field snapshot changed during processing")
        grouped = defaultdict(list)
        for d in docs:
            grouped[d["storm_id"]].append(d)
        heldout = set(sorted(storms, key=lambda s: sha256(s.encode()).hexdigest())[:21])
        events = [summarize_event(grouped[s], storms[s], run_id,
                  "descriptive_holdout" if s in heldout else "development") for s in sorted(grouped)]
        boundaries, candidates = stratify(events)
        for e in events:
            publish(db.event_characterisation, freeze_document(e))
        for e in db.event_characterisation.find({"run_id": run_id}):
            verify_document(e)
        if db.event_characterisation.count_documents({"run_id": run_id}) != len(events):
            raise ValueError("Event population mismatch")
        summary = dict(run_id=run_id, pairs=len(docs), storms=len(events),
                       accepted_vectors=sum(d["lk"]["n"] or 0 for d in docs),
                       global_outcomes=dict(Counter(d["global_motion"]["status"] for d in docs)),
                       source_outcomes=dict(Counter(d["source_outcome"] for d in docs)),
                       strata=boundaries, candidate_environments=candidates,
                       source_catalogue_fields_verified=len(checked),
                       document_inventory_sha256=digest([d["document_sha256"] for d in docs]),
                       event_inventory_sha256=digest([document_checksum(e) for e in events]),
                       elapsed_seconds=time.monotonic()-started)
        for name, data in (("per_time.jsonl", docs), ("per_event.jsonl", events)):
            path = out/name
            if not path.exists():
                temporary = path.with_suffix(".tmp")
                with temporary.open("w") as f:
                    for row in data:
                        f.write(canonical(row)+"\n")
                temporary.replace(path)
        if not (out/"summary.json").exists():
            atomic_json(out/"summary.json", summary)
        if previous is None or previous["status"] != "complete":
            db.characterisation_runs.update_one({"_id": run_id, "manifest_sha256": signature},
                  {"$set": {"status": "complete", "summary": clean(summary), "completed_at": datetime.now(timezone.utc)}})
        if not (out/"verification.json").exists():
            atomic_json(out/"verification.json", dict(status="passed", pairs=len(docs), storms=len(events),
                        source_catalogue_fields_verified=len(checked),
                        files={p.name: sha256(p.read_bytes()).hexdigest() for p in out.iterdir()
                               if p.is_file() and p.name not in ("coordinator.lock", "verification.json")}))
        return summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-id", default=DEFAULT_RUN)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--resume", action="store_true")
    a = p.parse_args(argv)
    if Path(a.run_id).name != a.run_id or a.run_id in (".", "..") or a.workers < 1:
        p.error("Use a simple run ID and positive worker count")
    if a.pilot and a.run_id == DEFAULT_RUN:
        p.error("Pilot requires a separate --run-id")
    from pysteps_param import get_db
    ROOT.mkdir(parents=True, exist_ok=True)
    summary = run_study(get_db(target_db="BOM_advection"), a.run_id, ROOT/a.run_id,
                        workers=a.workers, pilot=a.pilot, resume=a.resume)
    print(canonical(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
