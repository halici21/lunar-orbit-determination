"""EU M6 study: is the sigma-point RTS smoother of a finished SR-UKF run consistent, and is it better than the IEKS?

Predeclaration: ``studies/phase17/configs/eu_m6_sigma_point_smoother_predeclaration.json``. The gate seed runs
only when that file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read. Truth, noise and
tolerances are those of ``eu_m2_noise_mle.py`` (EU M2); the seed is new. Q and R are known to every estimator.

Per cell and trial, on the same truth, data and start: the SR-UKF (cubature3) and ``smooth_lunar_ukf`` on that
run, the EKF with its RTS smoother, the iterated EKF smoother (IEKS), and, report-only, ``smooth_lunar_ukf`` on a
run with the library's default point rule.

Every finished run is written to ``studies/phase17/generated/eu_m6_sigma_point_smoother/<commit>/`` (gitignored);
a restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m6_sigma_point_smoother.py --smoke        # trial 0 of the seen EU M2 seed
    python studies/phase17/scripts/eu_m6_sigma_point_smoother.py --workers 8    # gate run
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eu_m2_noise_mle import (  # noqa: E402  (first: it pins one BLAS thread before NumPy is imported)
    CKF3, MU_MOON, P0, ROOT, TOL, _add_noise, _arc, _build_clean_position_observations, _earth, _sun, _truth,
)

import numpy as np  # noqa: E402

from lunar_od.ekf import run_lunar_ekf, run_lunar_iterated_smoother  # noqa: E402
from lunar_od.filters import UnscentedTransformConfig, run_lunar_ukf  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from lunar_od.sigma_point_smoother import SmootherError, smooth_lunar_ukf  # noqa: E402
from tests.test_filters import _build_clean_range_rate_observations  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m6_sigma_point_smoother_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m6_sigma_point_smoother.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m6_sigma_point_smoother"
BASE_SEED = 20261214
SEEN_SEED = 20261210  # EU M2 gate seed, used by the pilot
TRIALS = 400
Q_TRUE = 1e-8  # m^2/s^3
STEP_S = 60.0
CELLS = {"pos200": ("position", 1.0), "pos2000": ("position", 10.0), "rr200": ("range_rate", 1.0)}  # prior sigma factor
EPOCHS = (0, 15, 30)  # index of the gate epochs on the 60 s grid
ESTIMATORS = ("filter", "m6", "ekf_rts", "ieks", "m6_unscented")
ANEES_INTERVAL = (5.4512, 6.5809)
Z = 3.059


def _setup(base_seed, cell, index):
    kind, factor = CELLS[cell]
    noise_rng, start_rng, truth_rng = (np.random.default_rng(s)
                                       for s in np.random.SeedSequence([base_seed, index]).spawn(3))
    x0, t, _, geo, _ = _arc(kind, duration_s=3601.0)
    truth = _truth(x0, t, Q_TRUE, truth_rng)
    build = _build_clean_position_observations if kind == "position" else _build_clean_range_rate_observations
    obs = _add_noise(build(t, truth, geo), kind, noise_rng)
    prior = P0 * factor**2
    guess = x0 + start_rng.multivariate_normal(np.zeros(6), prior)
    return truth, (t, obs, guess, prior, geo, MU_MOON, 0.0, 0.0, _earth, _sun)


def _errors(truth, t_update, states, covariances):
    """NEES, position and velocity error after the last update of every epoch."""
    last = np.append(np.diff(t_update) != 0.0, True)
    e = (states - truth[np.rint(t_update / STEP_S).astype(int)])[last]
    nees = [float(d @ np.linalg.solve(p, d)) for d, p in zip(e, covariances[last])]
    return {"nees": nees, "position_m": np.linalg.norm(e[:, :3], axis=1).tolist(),
            "velocity_mps": np.linalg.norm(e[:, 3:], axis=1).tolist()}


def _valid(states, covariances):
    """Gate G3: finite states, and a Cholesky factor of every covariance scaled to unit diagonal."""
    if not np.all(np.isfinite(states)):
        return False
    try:
        sigma = np.sqrt(np.diagonal(covariances, axis1=1, axis2=2))
        np.linalg.cholesky(covariances / (sigma[:, :, None] * sigma[:, None, :]))
    except np.linalg.LinAlgError:
        return False
    return bool(np.all(sigma > 0.0))


def _filter_smoother_outliers(ukf, smoothed):
    """Components with ``|x_filter - x_smooth| > 3 sqrt(diag(P_filter - P_smooth))``, last epoch excluded."""
    use = np.append(np.diff(ukf.t_update_s) != 0.0, False)  # last update of every epoch but the last one
    gap = np.diagonal(ukf.covariances - smoothed.covariances, axis1=1, axis2=2)[use]
    step = np.abs(ukf.state_estimates - smoothed.state_estimates)[use]
    positive = gap > 0.0
    return {"outliers": int(np.sum(step[positive] > 3.0 * np.sqrt(gap[positive]))),
            "components": int(np.sum(positive)), "not_positive": int(np.sum(~positive))}


def run(base_seed, cell, index):
    started, clock = time.strftime("%Y-%m-%dT%H:%M:%S"), time.perf_counter()
    truth, args = _setup(base_seed, cell, index)
    options = {"process_noise": Q_TRUE, "process_noise_model": "continuous_white_acceleration", **TOL}
    out, wall = {}, {}

    def timed(name, call):
        start = time.perf_counter()
        value = call()
        wall[name] = time.perf_counter() - start
        return value

    ukf = timed("filter", lambda: run_lunar_ukf(*args, config=CKF3, **options))
    out["filter"] = _errors(truth, ukf.t_update_s, ukf.state_estimates, ukf.covariances)
    ekf = timed("ekf_rts", lambda: run_lunar_ekf(*args, smooth=True, **options))
    ieks = timed("ieks", lambda: run_lunar_iterated_smoother(*args, **options))
    for name, sm in (("ekf_rts", ekf.smoothed), ("ieks", ieks.result.smoothed)):
        out[name] = _errors(truth, ukf.t_update_s, sm.state_estimates, sm.covariances)
    record = {"cell": cell, "trial": index, "ieks_status": ieks.status, "ieks_iterations": ieks.iterations}
    try:
        m6 = timed("m6", lambda: smooth_lunar_ukf(ukf, *args, config=CKF3, **options))
        out["m6"] = _errors(truth, ukf.t_update_s, m6.state_estimates, m6.covariances)
        sigma = np.sqrt(np.diagonal(m6.covariances, axis1=1, axis2=2))
        record |= {"valid": _valid(m6.state_estimates, m6.covariances), "error": None,
                   "filter_smoother": _filter_smoother_outliers(ukf, m6),
                   "m6_minus_ieks_sigma": float(np.max(np.abs(
                       m6.state_estimates - ieks.result.smoothed.state_estimates) / sigma))}
    except (SmootherError, np.linalg.LinAlgError) as exc:
        record |= {"valid": False, "error": repr(exc)}
    default = UnscentedTransformConfig()
    ukf_default = run_lunar_ukf(*args, config=default, **options)
    sm = smooth_lunar_ukf(ukf_default, *args, config=default, **options)
    out["m6_unscented"] = _errors(truth, ukf_default.t_update_s, sm.state_estimates, sm.covariances)
    return record | {"estimators": out, "wall_s": wall, "run_wall_s": time.perf_counter() - clock,
                     "started_local": started, "finished_local": time.strftime("%Y-%m-%dT%H:%M:%S")}


def _record_run(path, cell, index):
    """Run in the worker and write the record, so one failed run does not lose the finished ones."""
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(run(BASE_SEED, cell, index)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished run


def run_all(workers, checkpoint_dir):
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = {(cell, i): checkpoint_dir / f"{cell}_{i:03d}.json" for cell in CELLS for i in range(TRIALS)}
    pending = [key for key, path in paths.items() if not path.exists()]
    print(f"{len(paths) - len(pending)} of {len(paths)} runs already recorded", flush=True)
    start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(_record_run, paths[key], *key) for key in pending]
        for done, job in enumerate(as_completed(jobs), start=1):
            job.result()  # raises if the run failed
            if done % 50 == 0 or done == len(jobs):
                print(f"{time.strftime('%H:%M:%S')} {done} of {len(jobs)}, {time.perf_counter() - start:.0f} s",
                      flush=True)
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths.values()]


def _values(records, estimator, quantity):
    return np.array([r["estimators"][estimator][quantity] for r in records])


def _paired(difference):
    mean, se = float(np.mean(difference)), float(np.std(difference, ddof=1) / np.sqrt(len(difference)))
    return {"mean_m": mean, "standard_error_m": se, "upper_m": mean + Z * se, "lower_m": mean - Z * se}


def _cell_table(records):
    """ANEES, RMS and median errors at every epoch for every estimator (report-only)."""
    table = {}
    for name in ESTIMATORS:
        position, velocity = _values(records, name, "position_m"), _values(records, name, "velocity_mps")
        table[name] = {"anees": _values(records, name, "nees").mean(axis=0).tolist(),
                       "rms_position_m": np.sqrt((position**2).mean(axis=0)).tolist(),
                       "median_position_m": np.median(position, axis=0).tolist(),
                       "rms_velocity_mps": np.sqrt((velocity**2).mean(axis=0)).tolist(),
                       "median_velocity_mps": np.median(velocity, axis=0).tolist()}
    return table


def _report_only(records, usable):
    outliers = [r["filter_smoother"] for r in usable]
    sigma = [r["m6_minus_ieks_sigma"] for r in usable]
    status = [r["ieks_status"] for r in records]
    return {"ieks_status": {s: status.count(s) for s in sorted(set(status))},
            "m6_minus_ieks_sigma_median_max": [float(np.median(sigma)), max(sigma)],
            "filter_smoother": {k: sum(o[k] for o in outliers) for k in ("outliers", "components", "not_positive")},
            "wall_s_median": {k: float(np.median([r["wall_s"][k] for r in usable])) for k in usable[0]["wall_s"]}}


def score(records):
    """Gates, decision rule and hypotheses exactly as predeclared."""
    valid = sum(r["valid"] for r in records)
    cells, anees, gain, versus_ieks, ekf_first = {}, [], [], [], []
    for cell in CELLS:
        usable = [r for r in records if r["cell"] == cell and "m6" in r["estimators"]]
        cells[cell] = {"runs": len(usable), "epochs": _cell_table(usable), **_report_only(
            [r for r in records if r["cell"] == cell], usable)}
        nees = _values(usable, "m6", "nees")
        position = {name: _values(usable, name, "position_m") for name in ESTIMATORS}
        for j in EPOCHS:
            at = {"cell": cell, "epoch_min": j}
            anees.append(at | {"anees": float(nees[:, j].mean())})
            gain.append(at | _paired(position["m6"][:, j] - position["filter"][:, j]))
            versus_ieks.append(at | _paired(position["m6"][:, j] - position["ieks"][:, j]))
        ekf_first.append(cells[cell]["epochs"]["ekf_rts"]["anees"][0])
    low, high = ANEES_INTERVAL
    better = any(v["upper_m"] < 0.0 for v in versus_ieks)
    worse = any(v["lower_m"] > 0.0 for v in versus_ieks)
    gates = {
        "G1": {"tests": anees, "interval": [low, high], "pass": all(low <= a["anees"] <= high for a in anees)},
        "G2": {"tests": gain, "pass": all(g["upper_m"] < 0.0 for g in gain)},
        "G3": {"valid": valid, "of": len(CELLS) * TRIALS, "pass": valid == len(records) == len(CELLS) * TRIALS}}
    return {
        "gates": gates, "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "decision_rule_for_use": {"m6_minus_ieks": versus_ieks, "m6_better_somewhere": better,
                                  "m6_worse_somewhere": worse,
                                  "recommended_smoother": "M6" if better and not worse else "IEKS"},
        "hypotheses": {"H1": all(v["lower_m"] > 0.0 for v in versus_ieks if v["epoch_min"] == 0),
                       "H2": all(not low <= a <= high for a in ekf_first)},
        "errors": [r["error"] for r in records if r["error"]], "cells": cells}


def _compact(record):
    """Per-run values at the gate epochs; the full epoch histories stay in the checkpoints."""
    short = {name: {q: [float(f"{v[j]:.6g}") for j in EPOCHS] for q, v in e.items()}
             for name, e in record["estimators"].items()}
    return record | {"estimators": short}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="trial 0 of the seen seed; no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    if args.smoke:
        print(json.dumps([_compact(run(SEEN_SEED, cell, 0)) for cell in CELLS], indent=1))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the run records are keyed by it")
    records = run_all(args.workers, CHECKPOINTS / source["git_commit"])
    raw = {"base_seed": BASE_SEED, "q_true_m2_s3": Q_TRUE, "gate_epochs_min": EPOCHS, "workers": args.workers,
           "runs": [_compact(r) for r in records], "source": source, "source_at_end": source_revision(),
           "packages": package_versions()}
    scores = score(records)
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}), encoding="utf-8")
    print(json.dumps({k: v for k, v in scores.items() if k != "cells"}, indent=1))


if __name__ == "__main__":
    main()
