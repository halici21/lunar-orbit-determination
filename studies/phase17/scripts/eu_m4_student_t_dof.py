"""EU M4 study: degrees of freedom and scale of heavy-tailed measurement noise from the innovations of a UKF run.

Predeclaration: ``studies/phase17/configs/eu_m4_student_t_dof_predeclaration.json``. The gate seed runs only when that
file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read.

Per trial: process-noise truth (q 1e-8 m^2/s^3) on the EU M2 arc (1 h, 61 epochs, 3 stations); Student-t, Gaussian
or spiked Gaussian noise on the clean measurements; three CKF3 SR-UKF runs (Gaussian update, robust update with
``nu = 5``, robust update with the estimate and the station sigmas times ``s``). The estimate comes from the
innovations of the ``nu = 5`` run (``student_t_dof.robust_ukf_components`` and ``fit_student_t_dof``). A plain t fit
to ``e / sqrt(S_ii)`` is kept for hypothesis H1.

Every finished trial is written to ``studies/phase17/generated/eu_m4_student_t_dof/<commit>/`` (gitignored); a
restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m4_student_t_dof.py --smoke --workers 8   # seed 7, 10 trials per cell
    python studies/phase17/scripts/eu_m4_student_t_dof.py --workers 8           # gate run
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eu_m2_noise_mle import CKF3, MU_MOON, P0, ROOT, TOL, _arc, _earth, _sun, _truth  # noqa: E402  (one BLAS thread)

import numpy as np  # noqa: E402
from scipy.stats import binom, chi2  # noqa: E402
from scipy.stats import t as student_t  # noqa: E402

from lunar_od.filters import UKFAdaptiveConfig, run_lunar_ukf  # noqa: E402
from lunar_od.geometry import wrap_to_pi  # noqa: E402
from lunar_od.measurements import measurement_sigma_vector  # noqa: E402
from lunar_od.noise_mle import fit_noise_mle  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from tests.test_filters import _build_clean_position_observations, _build_clean_range_rate_observations  # noqa: E402
from lunar_od.student_t_dof import (  # noqa: E402
    DOF_UPPER, LR_LIMIT_95, STUDENT_T_PARAMETERS, fit_student_t_dof, likelihood_ratio_statistic,
    robust_ukf_components,
)

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m4_student_t_dof_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m4_student_t_dof.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m4_student_t_dof"
BASE_SEED, SMOKE_SEED = 20261218, 7
TRIALS, SMOKE_TRIALS = 200, 10
Q_M2_S3 = 1e-8
TYPES = {"position": (3, (2, 3)), "range_rate": (4, (3, 4))}  # components; observation columns that are angles
CELLS = {"T3": 3.0, "T5": 5.0, "T8": 8.0, "G": math.inf, "S": math.inf}
SPIKE_PROBABILITY, SPIKE_SIGMA = 0.02, 20.0
DOF_FLOOR = 2.01  # robust_student_t_dof must exceed 2 (filters.UKFAdaptiveConfig)
UPDATE_FROM = 30  # prediction share reported after the first 30 updates (the prior has decayed)


def draw_noise(rng, shape, cell):
    """Noise in station sigmas: independent t per component with unit scale, or Gaussian (with spikes in S)."""
    z = rng.standard_normal(shape)
    if math.isfinite(CELLS[cell]):
        z = z / np.sqrt(rng.chisquare(CELLS[cell], shape) / CELLS[cell])
    if cell == "S":
        z = z + SPIKE_SIGMA * rng.choice([-1.0, 1.0], shape) * (rng.uniform(size=shape) < SPIKE_PROBABILITY)
    return z


def _scaled(geo, factor):
    return dataclasses.replace(geo, stations=tuple(dataclasses.replace(
        s, sigma_range_m=s.sigma_range_m * factor, sigma_angle_rad=s.sigma_angle_rad * factor,
        sigma_range_rate_mps=None if s.sigma_range_rate_mps is None else s.sigma_range_rate_mps * factor)
        for s in geo.stations))


def _nees(error, covariance):
    scale = np.sqrt(np.diag(covariance))
    return float((error / scale) @ np.linalg.solve(covariance / np.outer(scale, scale), error / scale))


def _plain_t_fit(components):
    """t fitted to |e| / sqrt(S_ii) with S before inflation: the fit that ignores the prediction error (H1).

    ``y2 / (1 + g) = e^2 / S_ii``; the t density is symmetric, so the sign of ``e`` is not needed.
    """
    y = np.sqrt(components.y2 / (1.0 + components.g))
    fit = fit_noise_mle(lambda th: float(np.sum(student_t.logpdf(y / th["s"], th["nu"]) - math.log(th["s"]))),
                        STUDENT_T_PARAMETERS)
    return {"scale": fit.estimate["s"], "dof": fit.estimate["nu"], "converged": fit.converged}


def trial(base_seed, kind, cell, index, intervals=False):
    clock = time.perf_counter()
    rng = np.random.default_rng([base_seed, list(TYPES).index(kind), list(CELLS).index(cell), index])
    m, angles = TYPES[kind]
    x0, t, _, geo, _ = _arc(kind, duration_s=3601.0)
    truth = _truth(x0, t, Q_M2_S3, rng)
    build = _build_clean_position_observations if kind == "position" else _build_clean_range_rate_observations
    obs = build(t, truth, geo)
    sigma = measurement_sigma_vector(obs, geo, kind).reshape(-1, m)
    obs[:, 1:1 + m] += sigma * draw_noise(rng, sigma.shape, cell)
    for column in angles:
        obs[:, column] = wrap_to_pi(obs[:, column])
    start = x0 + rng.multivariate_normal(np.zeros(6), P0)

    def run(geometry, dof):
        adaptive = None if dof is None else UKFAdaptiveConfig(robust_measurement_update=True, robust_student_t_dof=dof)
        result = run_lunar_ukf(t, obs, start, P0, geometry, MU_MOON, 0.0, 0.0, _earth, _sun, config=CKF3,
                               process_noise=Q_M2_S3, process_noise_model="continuous_white_acceleration",
                               adaptive_config=adaptive, **TOL)
        error = result.final_state - truth[-1]
        return result, {"position_error_m": float(np.linalg.norm(error[:3])),
                        "nees": _nees(error, result.final_covariance)}

    record = {"type": kind, "cell": cell, "trial": index, "runs": {}}
    _, record["runs"]["gaussian"] = run(geo, None)
    robust, record["runs"]["nu5"] = run(geo, 5.0)
    r_cov = np.array([np.diag(sigma[i] ** 2) for i in robust.obs_indices])
    components = robust_ukf_components(robust, r_cov)
    fit = fit_student_t_dof(components, intervals=intervals)
    true_dof = CELLS[cell] if cell != "S" else math.inf
    lr = {"s": likelihood_ratio_statistic(components, fit, "s", 1.0)}
    if math.isfinite(true_dof):
        lr["nu"] = likelihood_ratio_statistic(components, fit, "nu", true_dof)
    record["fit"] = {k: getattr(fit, k) for k in ("scale", "dof", "converged", "dof_at_upper_bound",
                                                  "gaussian_limit_converged", "tail_statistic", "heavy_tails",
                                                  "scale_interval", "dof_interval")} | {"lr_at_truth": lr}
    record["plain_t_fit"] = _plain_t_fit(components)
    share = components.g.reshape(-1, m)[UPDATE_FROM:]
    record["prediction_share_median"] = np.median(share, axis=0).tolist()
    used = min(max(fit.dof, DOF_FLOOR), DOF_UPPER)
    _, record["runs"]["estimate"] = run(_scaled(geo, fit.scale), used)
    record["dof_used"] = used
    return record | {"wall_s": time.perf_counter() - clock}


def _record_trial(path, *key):
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(*key)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_all(base_seed, trials, workers, checkpoint_dir, intervals=False):
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = {(base_seed, k, c, i, intervals): checkpoint_dir / f"{k}_{c}_{i:03d}.json"
             for k in TYPES for c in CELLS for i in range(trials)}
    pending = [key for key, path in paths.items() if not path.exists()]
    print(f"{len(paths) - len(pending)} of {len(paths)} trials already recorded", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job in [pool.submit(_record_trial, paths[key], *key) for key in pending]:
            job.result()  # raises if the trial failed
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths.values()]


# --- scores -----------------------------------------------------------------------------------------------


def _counts(fit, cell):
    """A T-cell fit counts only when converged; in G a fit with nu on its upper bound also counts (as declared)."""
    return bool(fit["converged"] or (cell == "G" and fit["dof_at_upper_bound"]))


def _covered(fit, cell, name):
    return _counts(fit, cell) and fit["lr_at_truth"][name] <= LR_LIMIT_95


def _rms(records, run):
    return float(np.sqrt(np.mean([r["runs"][run]["position_error_m"] ** 2 for r in records])))


def _quantiles(values):
    return [float(v) for v in np.quantile(values, [0.1, 0.5, 0.9])]


def _summary(records):
    """Report-only values of one type and cell."""
    fits = [r["fit"] for r in records]
    runs = {run: {"rms_position_error_m": _rms(records, run),
                  "median_position_error_m": float(np.median([r["runs"][run]["position_error_m"] for r in records])),
                  "mean_nees": float(np.mean([r["runs"][run]["nees"] for r in records])),
                  "median_nees": float(np.median([r["runs"][run]["nees"] for r in records]))}
            for run in records[0]["runs"]}
    quantiles = {"nu": _quantiles([f["dof"] for f in fits]), "s": _quantiles([f["scale"] for f in fits]),
                 "nu_plain_t_fit": _quantiles([r["plain_t_fit"]["dof"] for r in records])}
    return {"quantiles_10_50_90": quantiles,
            "dof_at_upper_bound": sum(f["dof_at_upper_bound"] for f in fits),
            "converged": sum(f["converged"] for f in fits), "heavy_tails_found": sum(f["heavy_tails"] for f in fits),
            "runs": runs, "prediction_share_median": np.median([r["prediction_share_median"] for r in records],
                                                               axis=0).tolist(),
            "median_wall_s": float(np.median([r["wall_s"] for r in records]))}


def score(records, trials):
    """Gates and hypotheses exactly as predeclared."""
    groups = {(k, c): [r for r in records if r["type"] == k and r["cell"] == c] for k in TYPES for c in CELLS}
    tests = [(k, c, n) for k in TYPES for c in ("T3", "T5", "T8", "G") for n in (("s",) if c == "G" else ("nu", "s"))]
    covered = {f"{k}_{c}_{n}": sum(_covered(r["fit"], c, n) for r in groups[k, c]) for k, c, n in tests}
    least = int(binom.ppf(0.01 / len(covered), trials, 0.95))
    found = {f"{k}_{c}": sum(r["fit"]["heavy_tails"] for r in groups[k, c]) for k in TYPES for c in ("T3", "T5", "G")}
    gates = {
        "G1": {"covered": covered, "at_least": least, "pass": all(v >= least for v in covered.values())},
        "G2": {"heavy_tails_found": found, "T3_T5_at_least": 190, "G_at_most": 10,
               "pass": all(v <= 10 if n.endswith("_G") else v >= 190 for n, v in found.items())}}
    t_cells = [(k, c) for k in TYPES for c in ("T3", "T5", "T8")]
    medians = {f"{k}_{c}": {"plain": float(np.median([r["plain_t_fit"]["dof"] for r in groups[k, c]])),
                            "convolved": float(np.median([r["fit"]["dof"] for r in groups[k, c]]))} for k, c in t_cells}
    ratio = {f"{k}_{c}": _rms(groups[k, c], "nu5") / _rms(groups[k, c], "estimate") for k, c in t_cells}
    high = float(chi2.ppf(0.9995, 6 * trials) / trials)
    nees_rr_t3 = {run: float(np.mean([r["runs"][run]["nees"] for r in groups["range_rate", "T3"]]))
                  for run in ("nu5", "estimate")}
    return {
        "gates": gates, "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "hypotheses": {
            "H1": {"median_nu": medians, "supported": all(v["plain"] > v["convolved"] for v in medians.values())},
            "H2": {"rms_ratio_nu5_over_estimate": ratio, "supported": all(v <= 1.05 for v in ratio.values())},
            "H3": {"mean_nees_range_rate_T3": nees_rr_t3, "limit": high,
                   "supported": all(v > high for v in nees_rr_t3.values())}},
        "cells": {"_".join(key): _summary(value) for key, value in groups.items()}}


def check_scoring(records):
    """Independent path for the seen-seed check: truth inside the root-found interval vs the statistic at truth."""
    disagree = []
    for r in records:
        f = r["fit"]
        for name, truth in (("s", 1.0), ("nu", CELLS[r["cell"]])):
            if name not in f["lr_at_truth"]:
                continue
            low, high = f["scale_interval"] if name == "s" else f["dof_interval"]
            inside = (low is None or low <= truth) and (high is None or truth <= high)
            if inside != (f["lr_at_truth"][name] <= LR_LIMIT_95):
                disagree.append((r["type"], r["cell"], r["trial"], name, f["lr_at_truth"][name], low, high))
    return disagree


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="seed 7, 10 trials per cell; not evidence")
    parser.add_argument("--workers", type=int, default=1, help="worker processes")
    args = parser.parse_args()
    source = source_revision()
    if args.smoke:
        folder = CHECKPOINTS / f"smoke-{time.strftime('%Y%m%d-%H%M%S')}"
        records = run_all(SMOKE_SEED, SMOKE_TRIALS, args.workers, folder, intervals=True)
        print(json.dumps(score(records, SMOKE_TRIALS), indent=1))
        print("interval vs statistic disagreements:", check_scoring(records))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    start = time.perf_counter()
    records = run_all(BASE_SEED, TRIALS, args.workers, CHECKPOINTS / source["git_commit"])
    scores = score(records, TRIALS)
    raw = {"base_seed": BASE_SEED, "trials_per_cell": TRIALS, "cells": {k: str(v) for k, v in CELLS.items()},
           "workers": args.workers, "wall_s": time.perf_counter() - start, "trials": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
