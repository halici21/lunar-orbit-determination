"""EU M2b study: the filter solution averaged over the posterior of the process-noise PSD, against the MLE.

Predeclaration: ``studies/phase17/configs/eu_m2b_noise_marginal_predeclaration.json``. The gate seed runs only
when that file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read. The problem, truth
and filter are those of ``eu_m2_noise_mle.py`` (EU M2), whose helpers are reused; the seed is new.

Per trial, on common random numbers:

1. ``noise_mle.fit_noise_mle`` of (``r_scale``, ``snc_psd_m2_s3``) with its default stopping tolerance, and the
   Newton step that remains at the reported optimum (gate G1);
2. ``run_lunar_ukf`` on the fixed grid ``Q_GRID`` with ``r_scale`` at its MLE, ``noise_marginal.noise_posterior``
   and ``noise_marginal.marginal_state`` (gates G2 to G4);
3. final-epoch NEES of the mixture, of the filter at the MLE and of the filter at the true values.

Every finished trial is written to ``studies/phase17/generated/eu_m2b_noise_marginal/<commit>/`` (gitignored);
a restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m2b_noise_marginal.py --smoke        # seed 1, trial 0; no gate statistics
    python studies/phase17/scripts/eu_m2b_noise_marginal.py --workers 8    # gate run
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eu_m2_noise_mle import (  # noqa: E402  (first: it pins one BLAS thread before NumPy is imported)
    CKF3, MU_MOON, P0, PARAMETERS, ROOT, TOL, _add_noise, _arc, _build_clean_position_observations, _covered,
    _earth, _nees, _sun, _truth, binomial_acceptance,
)

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from lunar_od.diagnostics import chi_square_average_interval  # noqa: E402
from lunar_od.filters import run_lunar_ukf  # noqa: E402
from lunar_od.innovation_likelihood import ukf_innovation_log_likelihood  # noqa: E402
from lunar_od.noise_marginal import marginal_state, noise_posterior  # noqa: E402
from lunar_od.noise_mle import fit_noise_mle, lunar_ukf_log_likelihood  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m2b_noise_marginal_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m2b_noise_marginal.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m2b_noise_marginal"
BASE_SEED = 20261212
TRIALS = 100
Q_GRID = np.logspace(-12.0, -6.0, 25)  # m^2/s^3, 0.25 decade apart
NEWTON_LIMIT_SIGMA = 0.02
NAMES = tuple(p.name for p in PARAMETERS)
SNC = {"process_noise_model": "continuous_white_acceleration"}
VARIANTS = ("marginal", "mle", "truth", "marginal_log_uniform")


def newton_step_sigma(fn, fit, step=1e-2):
    """Newton step left at the reported optimum, per parameter in units of its sigma; None without a covariance."""
    if fit.log_covariance is None:
        return None
    u = np.log([fit.estimate[n] for n in NAMES])
    gradient = [(fn(dict(zip(NAMES, np.exp(u + step * e)))) - fn(dict(zip(NAMES, np.exp(u - step * e))))) / (2.0 * step)
                for e in np.eye(u.size)]
    return (fit.log_covariance @ gradient / np.sqrt(np.diag(fit.log_covariance))).tolist()


def _solve_grid(args):
    """Log-likelihood, final state and final covariance of the filter at every ``Q_GRID`` value."""
    runs = [run_lunar_ukf(*args, config=CKF3, **TOL, process_noise=float(q), **SNC) for q in Q_GRID]
    return (np.array([ukf_innovation_log_likelihood(r).log_likelihood for r in runs]),
            np.array([r.final_state for r in runs]), np.array([r.final_covariance for r in runs]))


def _mixture_nees(truth_final, grid, ll, states, covariances, **kw):
    post = noise_posterior(grid, ll, **kw)
    mean, cov = marginal_state(post.weights, states, covariances)
    e = mean - truth_final
    return post, float(e @ np.linalg.solve(cov, e))


def trial(base_seed, index, q_true):
    started = time.strftime("%Y-%m-%dT%H:%M:%S")
    noise_rng, start_rng, truth_rng = (np.random.default_rng(s)
                                       for s in np.random.SeedSequence([base_seed, index]).spawn(3))
    x0, t, _, geo, _ = _arc("position", duration_s=3601.0)
    truth = _truth(x0, t, q_true, truth_rng)
    obs = _add_noise(_build_clean_position_observations(t, truth, geo), "position", noise_rng)
    guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)
    args = (t, obs, guess, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun)
    fn = lunar_ukf_log_likelihood(args, {"config": CKF3, **TOL})
    clock = time.perf_counter()
    fit = fit_noise_mle(fn, PARAMETERS)
    fit_wall = time.perf_counter() - clock
    s = math.sqrt(fit.estimate["r_scale"])
    geo_hat = dataclasses.replace(geo, stations=tuple(
        dataclasses.replace(st, sigma_range_m=st.sigma_range_m * s, sigma_angle_rad=st.sigma_angle_rad * s)
        for st in geo.stations))
    args_hat = (*args[:4], geo_hat, *args[5:])
    grid = _solve_grid(args_hat)
    post, nees = _mixture_nees(truth[-1], Q_GRID, *grid)
    flat_post, flat_nees = _mixture_nees(truth[-1], Q_GRID, *grid, prior="log_uniform")
    _, coarse_nees = _mixture_nees(truth[-1], Q_GRID[::2], *(a[::2] for a in grid))
    return {
        "trial": index, "estimate": fit.estimate, "log_likelihood": fit.log_likelihood,
        "converged": fit.converged, "message": fit.message, "evaluations": fit.evaluations,
        "at_bound": fit.at_bound, "wald_interval_95": fit.wald_interval_95,
        "sigma_log": None if fit.log_covariance is None else np.sqrt(np.diag(fit.log_covariance)).tolist(),
        "newton_step_sigma": newton_step_sigma(fn, fit),
        "grid_log_likelihood": grid[0].tolist(), "weights": post.weights.tolist(),
        "credible_interval_95": post.credible_interval_95, "log_uniform_first_weight": float(flat_post.weights[0]),
        "nees_marginal": nees, "nees_marginal_log_uniform": flat_nees, "nees_marginal_half_grid": coarse_nees,
        "nees_mle": _nees(args_hat, truth[-1], process_noise=fit.estimate["snc_psd_m2_s3"], **SNC)[0],
        "nees_truth": _nees(args, truth[-1], process_noise=q_true, **SNC)[0],
        "fit_wall_s": fit_wall, "trial_wall_s": time.perf_counter() - clock, "started_local": started,
        "finished_local": time.strftime("%Y-%m-%dT%H:%M:%S")}


def _record_trial(path, *trial_args):
    """Run one trial in the worker and write its record, so one failed trial does not lose the finished ones."""
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(*trial_args)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_trials(q_true, workers, checkpoint_dir):
    """Records of the gate trials in index order; finished trials in ``checkpoint_dir`` are reused."""
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = [checkpoint_dir / f"trial_{i:03d}.json" for i in range(TRIALS)]
    pending = [i for i, path in enumerate(paths) if not path.exists()]
    print(f"{TRIALS - len(pending)} of {TRIALS} trials already recorded", flush=True)
    start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(_record_trial, paths[i], BASE_SEED, i, q_true): i for i in pending}
        for done, job in enumerate(as_completed(jobs), start=1):
            job.result()  # raises if the trial failed
            print(f"{time.strftime('%H:%M:%S')} trial {jobs[job]} recorded, {done} of {len(pending)}, "
                  f"{time.perf_counter() - start:.0f} s", flush=True)
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths]


def _paired(difference):
    return {"mean": float(np.mean(difference)), "standard_error": float(np.std(difference, ddof=1) / math.sqrt(len(difference)))}


def _gates(tr, q_true):
    n = len(tr)
    interval = chi_square_average_interval(6, n, confidence=0.99)
    tail_point = float(chi2.ppf(0.99, 6))
    cover_region, tail_region = binomial_acceptance(n), binomial_acceptance(n, p=0.01)
    newton = [None if r["newton_step_sigma"] is None or any(r["at_bound"].values())
              else max(abs(v) for v in r["newton_step_sigma"]) for r in tr]
    cover = {"r_scale_wald": sum(_covered(r["wald_interval_95"]["r_scale"], 1.0) for r in tr),
             "snc_psd_credible": sum(_covered(r["credible_interval_95"], q_true) for r in tr)}
    anees = float(np.mean([r["nees_marginal"] for r in tr]))
    tail = sum(r["nees_marginal"] > tail_point for r in tr)
    return {
        "G1": {"converged": sum(r["converged"] for r in tr),
               "newton_step_within_limit": sum(v is not None and v <= NEWTON_LIMIT_SIGMA for v in newton),
               "largest_newton_step_sigma": max((v for v in newton if v is not None), default=None),
               "pass": all(r["converged"] for r in tr) and all(v is not None and v <= NEWTON_LIMIT_SIGMA for v in newton)},
        "G2": {"coverage_count": cover, "acceptance_region_99": cover_region,
               "pass": all(cover_region[0] <= c <= cover_region[1] for c in cover.values())},
        "G3": {"anees": anees, "interval_99": interval, "pass": bool(interval[0] < anees < interval[1])},
        "G4": {"count_above": tail, "nees_limit": tail_point, "acceptance_region_99": tail_region,
               "pass": bool(tail <= tail_region[1])}}


def score(tr, q_true):
    gates = _gates(tr, q_true)
    nees = {v: np.array([r[f"nees_{v}"] for r in tr]) for v in VARIANTS}
    log_error = {k: [math.log(r["estimate"][k] / true) for r in tr] for k, true in zip(NAMES, (1.0, q_true))}
    half = np.array([r["nees_marginal_half_grid"] for r in tr])
    limit = gates["G4"]["nees_limit"]
    return {
        "trials": len(tr), "gates": gates,
        "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "variants": {v: {"anees": float(np.mean(a)), "median_nees": float(np.median(a)), "max_nees": float(np.max(a)),
                         "count_above_limit": int(np.sum(a > limit))} for v, a in nees.items()},
        "paired_nees_difference": {"marginal_minus_mle": _paired(nees["marginal"] - nees["mle"]),
                                   "marginal_minus_truth": _paired(nees["marginal"] - nees["truth"])},
        "snc_psd_wald_coverage": sum(_covered(r["wald_interval_95"]["snc_psd_m2_s3"], q_true) for r in tr),
        "at_bound": {k: sum(r["at_bound"][k] for r in tr) for k in NAMES},
        "median_estimate": {k: float(np.median([r["estimate"][k] for r in tr])) for k in NAMES},
        "median_log_error": {k: float(np.median(v)) for k, v in log_error.items()},
        "mean_posterior_mean_log10_q": float(np.mean([np.dot(r["weights"], np.log10(Q_GRID)) for r in tr])),
        "largest_edge_weights": [max(r["weights"][0] for r in tr), max(r["weights"][-1] for r in tr)],
        "largest_nees_change_half_grid": float(np.max(np.abs(half - nees["marginal"]))),
        "messages": {m: sum(r["message"] == m for r in tr) for m in sorted({r["message"] for r in tr})},
        "evaluations_median_max": [float(np.median([r["evaluations"] for r in tr])), max(r["evaluations"] for r in tr)],
        "trial_wall_s_median_max": [float(np.median([r["trial_wall_s"] for r in tr])), max(r["trial_wall_s"] for r in tr)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="seed 1, trial 0; prints the record, no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    q_true = float(decl["data"]["q_true_m2_s3"])
    if args.smoke:
        print(json.dumps(trial(1, 0, q_true), indent=1))
        return
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    records = run_trials(q_true, args.workers, CHECKPOINTS / source["git_commit"])
    raw = {"base_seed": BASE_SEED, "q_true_m2_s3": q_true, "q_grid_m2_s3": Q_GRID.tolist(), "workers": args.workers,
           "trials": records, "source": source, "source_at_end": source_revision(), "packages": package_versions()}
    out = {"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": score(records, q_true), "raw": raw}
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["scores"], indent=1))


if __name__ == "__main__":
    main()
