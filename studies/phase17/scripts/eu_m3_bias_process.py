"""EU M3 study: sigma and correlation time of a measurement bias from the residuals of a finished batch fit.

Predeclaration: ``studies/phase17/configs/eu_m3_bias_process_predeclaration.json`` (scope B). The gate seed runs only
when that file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read.

Per trial: correlated and/or white noise on the clean measurements of the F4 G3 arc (1 h, 3 stations); nonlinear batch
fit with white weights; residuals and partials at the solution; ``bias_process_fit.fit_bias_process``; a second batch
fit with the estimate in the existing setting ``measurement_correlation_time_s``; one ``gls_step`` with the bias plus
white estimate. NEES is that of the arc-initial state.

Every finished trial is written to ``studies/phase17/generated/eu_m3_bias_process/<commit>/`` (gitignored); a
restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m3_bias_process.py --smoke --workers 8   # seed 7, 10 trials per cell
    python studies/phase17/scripts/eu_m3_bias_process.py --workers 8           # gate run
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
from eu_m2_noise_mle import MU_MOON, ROOT, TOL, _arc, _earth, _sun  # noqa: E402  (pins one BLAS thread)

import numpy as np  # noqa: E402
from scipy.stats import binom, chi2  # noqa: E402

from lunar_od.bias_process_fit import (  # noqa: E402
    BIAS_PROCESS_PARAMETERS, WHITE_PART_LIMIT, bias_process_log_likelihood, fit_bias_process, gls_step,
)
from lunar_od.dynamics import propagate_augmented_state  # noqa: E402
from lunar_od.estimators import estimate_position_bls_lm, estimate_range_rate_bls_lm  # noqa: E402
from lunar_od.measurements import (  # noqa: E402
    compute_position_residuals_analytic, compute_range_rate_residuals_analytic, measurement_sigma_vector,
)
from lunar_od.noise_mle import fit_noise_mle  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m3_bias_process_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m3_bias_process.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m3_bias_process"
BASE_SEED, SMOKE_SEED = 20261217, 7
TRIALS, SMOKE_TRIALS = 200, 10
TYPES = {"position": (estimate_position_bls_lm, compute_position_residuals_analytic, 3),
         "range_rate": (estimate_range_rate_bls_lm, compute_range_rate_residuals_analytic, 4)}
CELLS = {"C1": {"sigma_bias": 1.0, "tau_s": 600.0, "sigma_white": 0.0},
         "C2": {"sigma_bias": 1.0, "tau_s": 1800.0, "sigma_white": 0.0},
         "C3": {"sigma_bias": 1.0, "tau_s": 600.0, "sigma_white": 1.0},
         "C4": {"sigma_bias": 0.0, "tau_s": None, "sigma_white": 1.0}}
LR_95 = 3.841  # chi2_1(0.95), as predeclared
SUCCESS = ("Converged", "J-Stab")


def draw_noise(rng, times, groups, truth):
    """Noise in station sigmas: the bias from its exact recursion per series, then the white part."""
    z, last, bias = rng.standard_normal(times.size), {}, np.zeros(times.size)
    if truth["sigma_bias"]:
        for i, group in enumerate(groups.tolist()):
            rho = 0.0 if group not in last else math.exp(-(times[i] - times[last[group]]) / truth["tau_s"])
            previous = bias[last[group]] if group in last else 0.0
            bias[i] = rho * previous + truth["sigma_bias"] * math.sqrt(1.0 - rho**2) * z[i]
            last[group] = i
    return bias + truth["sigma_white"] * rng.standard_normal(times.size)


def residuals_and_partials(kind, x, t, obs, geo, sigma):
    """Post-fit residuals and partials with respect to the arc-initial state, divided by the station sigma."""
    _, residual_function, components = TYPES[kind]
    history = propagate_augmented_state(t, np.concatenate([x, np.eye(6).reshape(-1, order="F")]), MU_MOON, 0.0, 0.0,
                                        _earth, _sun, **TOL)
    residual, _, local = residual_function(history[:, :6], obs, geo)
    epoch = obs[:, -1].astype(int) - 1
    transition = np.array([history[i, 6:42].reshape(6, 6, order="F") for i in epoch])
    partials = np.einsum("nij,njk->nik", np.asarray(local).reshape(-1, components, 6), transition).reshape(-1, 6)
    return np.asarray(residual).reshape(-1) / sigma, partials / sigma[:, None]


def _scaled(geo, factor):
    return dataclasses.replace(geo, stations=tuple(dataclasses.replace(
        s, sigma_range_m=s.sigma_range_m * factor, sigma_angle_rad=s.sigma_angle_rad * factor,
        sigma_range_rate_mps=None if s.sigma_range_rate_mps is None else s.sigma_range_rate_mps * factor)
        for s in geo.stations))


def _lr_at_truth(function, parameters, fit, truth):
    """``2 (l_max - l_profile(truth))`` per parameter: the truth lies in the 95 % interval when it is <= 3.841."""
    out = {}
    for p in parameters:
        rest = [q for q in parameters if q.name != p.name]
        fixed = fit_noise_mle(lambda theta, name=p.name: function({**theta, name: truth[name]}), rest)
        out[p.name] = 2.0 * (fit.log_likelihood - fixed.log_likelihood)
    return out


def _nees(error, covariance):
    scale = np.sqrt(np.diag(covariance))
    return float((error / scale) @ np.linalg.solve(covariance / np.outer(scale, scale), error / scale))


def trial(base_seed, kind, cell, index):
    clock = time.perf_counter()
    rng = np.random.default_rng([base_seed, list(TYPES).index(kind), list(CELLS).index(cell), index])
    estimator, _, components = TYPES[kind]
    truth = CELLS[cell]
    x0, t, _, geo, clean = _arc(kind, duration_s=3601.0)
    sigma = measurement_sigma_vector(clean, geo, kind)
    times = np.repeat(clean[:, 0], components)
    groups = np.repeat(clean[:, -2].astype(int), components) * components + np.tile(np.arange(components), len(clean))
    obs = clean.copy()
    obs[:, 1:1 + components] += (sigma * draw_noise(rng, times, groups, truth)).reshape(-1, components)
    record = {"type": kind, "cell": cell, "trial": index, "status": {}, "nees": {}}

    def batch(name, start, geometry, tau):
        x, status, stats = estimator(t, obs, start, geometry, MU_MOON, 0.0, 0.0, _earth, _sun, return_posterior=True,
                                     measurement_correlation_time_s=tau, **TOL)
        record["status"][name], record["nees"][name] = status, _nees(x - x0, stats.posterior_covariance)
        return x

    x = batch("white_weights", x0, geo, None)
    residual, partials = residuals_and_partials(kind, x, t, obs, geo, sigma)
    fit = fit_bias_process(times, residual, partials, groups)
    for name, result in (("bias", fit.bias), ("bias_and_white", fit.bias_and_white)):
        record[name] = {"estimate": result.estimate, "converged": result.converged, "at_bound": result.at_bound}
    record["white_part_statistic"] = fit.white_part_statistic
    batch("plug_in", x, _scaled(geo, fit.bias.estimate["sigma_bias"]), fit.bias.estimate["tau_s"])
    dx, covariance = gls_step(times, residual, partials, groups, fit.bias_and_white.estimate)
    record["nees"]["gls"] = _nees(x + dx - x0, covariance)
    if cell in ("C1", "C2"):
        batch("true_tau", x, geo, truth["tau_s"])
        naive_function = bias_process_log_likelihood(times, residual, None, groups)
        naive = fit_noise_mle(naive_function, BIAS_PROCESS_PARAMETERS[:2])
        record["without_partials"] = {"estimate": naive.estimate, "converged": naive.converged, "lr_at_truth":
                                      _lr_at_truth(naive_function, BIAS_PROCESS_PARAMETERS[:2], naive, truth)}
    if cell != "C4":
        model, result = (("bias_and_white", fit.bias_and_white) if cell == "C3" else ("bias", fit.bias))
        function = bias_process_log_likelihood(times, residual, partials, groups)
        parameters = BIAS_PROCESS_PARAMETERS[:len(result.names)]
        record[model]["lr_at_truth"] = _lr_at_truth(function, parameters, result, truth)
    return record | {"wall_s": time.perf_counter() - clock}


def _record_trial(path, *key):
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(*key)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_all(base_seed, trials, workers, checkpoint_dir):
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = {(base_seed, k, c, i): checkpoint_dir / f"{k}_{c}_{i:03d}.json"
             for k in TYPES for c in CELLS for i in range(trials)}
    pending = [key for key, path in paths.items() if not path.exists()]
    print(f"{len(paths) - len(pending)} of {len(paths)} trials already recorded", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job in [pool.submit(_record_trial, paths[key], *key) for key in pending]:
            job.result()  # raises if the trial failed
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths.values()]


# --- scores -----------------------------------------------------------------------------------------------


def _covered(fit, name):
    return bool(fit["converged"] and fit["lr_at_truth"][name] <= LR_95)


def _nees_gate(groups, name, cells, trials):
    """Mean NEES against the two-sided chi-square interval, 1 % split over all tests of the gate."""
    tail = 0.01 / (len(TYPES) * len(cells)) / 2.0
    low, high = (chi2.ppf([tail, 1.0 - tail], 6 * trials) / trials).tolist()
    tests = {}
    for key, records in groups.items():
        if key[1] in cells:
            bad = [r["trial"] for r in records if not set(r["status"].values()) <= set(SUCCESS)]
            mean = float(np.mean([r["nees"][name] for r in records]))
            tests["_".join(key)] = {"mean_nees": mean, "failed_batch_fits": bad, "pass": low < mean < high and not bad}
    return {"interval": [low, high], "tests": tests, "pass": all(v["pass"] for v in tests.values())}


def _quantiles(values):
    return [float(v) for v in np.quantile(values, [0.1, 0.5, 0.9])]


def _summary(records):
    """Report-only values of one type and cell."""
    out = {"mean_nees": {n: float(np.mean([r["nees"][n] for r in records])) for n in records[0]["nees"]}}
    for model in ("bias", "bias_and_white", "without_partials"):
        if model in records[0]:
            fits = [r[model] for r in records]
            out[model] = {"converged": sum(f["converged"] for f in fits), "quantiles_10_50_90":
                          {n: _quantiles([f["estimate"][n] for f in fits]) for n in fits[0]["estimate"]}}
            if "at_bound" in fits[0]:
                out[model]["at_bound"] = {n: sum(f["at_bound"][n] for f in fits) for n in fits[0]["at_bound"]}
    return out | {"median_wall_s": float(np.median([r["wall_s"] for r in records]))}


def score(records, trials):
    """Gates and hypotheses exactly as predeclared."""
    groups = {(k, c): [r for r in records if r["type"] == k and r["cell"] == c] for k in TYPES for c in CELLS}
    covered = {f"{k}_{c}_{n}": sum(_covered(r[model], n) for r in groups[k, c])
               for k in TYPES for c, model in (("C1", "bias"), ("C2", "bias"), ("C3", "bias_and_white"))
               for n in groups[k, c][0][model]["lr_at_truth"]}
    least = int(binom.ppf(0.01 / len(covered), trials, 0.95))
    found = {f"{k}_{c}": sum(r["white_part_statistic"] > WHITE_PART_LIMIT for r in groups[k, c])
             for k in TYPES for c in ("C1", "C2", "C3")}
    most = int(binom.isf(0.01 / 4, trials, 0.05))
    gates = {
        "G1": {"covered": covered, "at_least": least, "pass": all(v >= least for v in covered.values())},
        "G2": _nees_gate(groups, "plug_in", ("C1", "C2", "C4"), trials),
        "G3": {"white_part_found": found, "C3_at_least": math.ceil(0.95 * trials), "C1_C2_at_most": most,
               "pass": all(v >= 0.95 * trials if n.endswith("C3") else v <= most for n, v in found.items())},
        "G4": _nees_gate(groups, "gls", tuple(CELLS), trials)}
    naive = {f"{k}_{c}_{n}": sum(_covered(r["without_partials"], n) for r in groups[k, c])
             for k in TYPES for c in ("C1", "C2") for n in ("sigma_bias", "tau_s")}
    plug_in_c3 = {k: float(np.mean([r["nees"]["plug_in"] for r in groups[k, "C3"]])) for k in TYPES}
    return {
        "gates": gates, "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "hypotheses": {
            "H1": {"covered_without_partials": naive, "supported": naive["position_C2_tau_s"] < least},
            "H2": {"mean_nees_plug_in_C3": plug_in_c3,
                   "supported": all(v > gates["G2"]["interval"][1] for v in plug_in_c3.values())}},
        "cells": {"_".join(key): _summary(value) for key, value in groups.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="seed 7, 10 trials per cell; not evidence")
    parser.add_argument("--workers", type=int, default=1, help="worker processes")
    args = parser.parse_args()
    source = source_revision()
    if args.smoke:
        folder = CHECKPOINTS / f"smoke-{time.strftime('%Y%m%d-%H%M%S')}"
        print(json.dumps(score(run_all(SMOKE_SEED, SMOKE_TRIALS, args.workers, folder), SMOKE_TRIALS), indent=1))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    start = time.perf_counter()
    records = run_all(BASE_SEED, TRIALS, args.workers, CHECKPOINTS / source["git_commit"])
    scores = score(records, TRIALS)
    raw = {"base_seed": BASE_SEED, "trials_per_cell": TRIALS, "cells": CELLS, "workers": args.workers,
           "wall_s": time.perf_counter() - start, "trials": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
