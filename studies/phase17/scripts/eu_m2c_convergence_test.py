"""EU M2c study: is ``NoiseMLEResult.converged`` a correct statement about the distance to the optimum?

Predeclaration: ``studies/phase17/configs/eu_m2c_convergence_test_predeclaration.json``. The gate seed runs only
when that file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read. The problem, truth
and filter are those of ``eu_m2_noise_mle.py`` (EU M2), whose helpers are reused; the seed is new.

Per trial:

1. ``noise_mle.fit_noise_mle`` from start A (EU M2) and from start B on the other side of the true values
   (gates G1 and G2);
2. ``noise_mle.check_convergence`` at four points 0.1 sigma away from the start A estimate (gate G3).

Every finished trial is written to ``studies/phase17/generated/eu_m2c_convergence_test/<commit>/`` (gitignored);
a restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m2c_convergence_test.py --smoke        # seed 1, trial 0; no gate statistics
    python studies/phase17/scripts/eu_m2c_convergence_test.py --workers 8    # gate run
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
    _earth, _sun, _truth,
)
from eu_m2b_noise_marginal import newton_step_sigma  # noqa: E402

import numpy as np  # noqa: E402

from lunar_od.noise_mle import check_convergence, fit_noise_mle, lunar_ukf_log_likelihood  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m2c_convergence_test_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m2c_convergence_test.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m2c_convergence_test"
BASE_SEED = 20261213
TRIALS = 100
Q_TRUE = 1e-8  # m^2/s^3
NAMES = tuple(p.name for p in PARAMETERS)
START_B = {"r_scale": 2.0, "snc_psd_m2_s3": 1e-6}
STARTS = {"A": PARAMETERS, "B": tuple(dataclasses.replace(p, initial=START_B[p.name]) for p in PARAMETERS)}
DISPLACEMENT_SIGMA = 0.1
AGREEMENT_LIMIT_SIGMA = 0.04


def _likelihood(base_seed, index):
    noise_rng, start_rng, truth_rng = (np.random.default_rng(s)
                                       for s in np.random.SeedSequence([base_seed, index]).spawn(3))
    x0, t, _, geo, _ = _arc("position", duration_s=3601.0)
    truth = _truth(x0, t, Q_TRUE, truth_rng)
    obs = _add_noise(_build_clean_position_observations(t, truth, geo), "position", noise_rng)
    guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)
    return lunar_ukf_log_likelihood((t, obs, guess, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun), {"config": CKF3, **TOL})


def _fit_record(fn, parameters):
    clock = time.perf_counter()
    fit = fit_noise_mle(fn, parameters)
    wall = time.perf_counter() - clock
    return fit, {
        "estimate": fit.estimate, "log_likelihood": fit.log_likelihood, "converged": fit.converged,
        "message": fit.message, "optimiser_flag": "optimiser: CONVERGENCE" in fit.message,
        "evaluations": fit.evaluations, "at_bound": fit.at_bound, "wald_interval_95": fit.wald_interval_95,
        "sigma_log": None if fit.log_covariance is None else np.sqrt(np.diag(fit.log_covariance)).tolist(),
        "newton_step_sigma": fit.newton_step_sigma, "newton_step_sigma_step_1e-2": newton_step_sigma(fn, fit),
        "fit_wall_s": wall}


def _displaced_records(fn, fit):
    """``check_convergence`` at the estimate moved by +/- 0.1 sigma along each parameter."""
    if fit.log_covariance is None:
        return None
    sigma = np.sqrt(np.diag(fit.log_covariance))
    out = []
    for i, name in enumerate(NAMES):
        for sign in (1.0, -1.0):
            theta = dict(fit.estimate)
            theta[name] *= math.exp(sign * DISPLACEMENT_SIGMA * sigma[i])
            check = check_convergence(fn, PARAMETERS, theta)
            out.append({"parameter": name, "displacement_sigma": sign * DISPLACEMENT_SIGMA,
                        "converged": check.converged, "reason": check.reason,
                        "newton_step_sigma": check.newton_step_sigma})
    return out


def trial(base_seed, index):
    started, clock = time.strftime("%Y-%m-%dT%H:%M:%S"), time.perf_counter()
    fn = _likelihood(base_seed, index)
    fits, records = {}, {}
    for start, parameters in STARTS.items():
        fits[start], records[start] = _fit_record(fn, parameters)
    sigma = records["A"]["sigma_log"]
    difference = None if sigma is None else [
        math.log(fits["B"].estimate[n] / fits["A"].estimate[n]) / s for n, s in zip(NAMES, sigma)]
    return {"trial": index, "fits": records, "b_minus_a_sigma": difference,
            "displaced": _displaced_records(fn, fits["A"]), "trial_wall_s": time.perf_counter() - clock,
            "started_local": started, "finished_local": time.strftime("%Y-%m-%dT%H:%M:%S")}


def _record_trial(path, index):
    """Run one trial in the worker and write its record, so one failed trial does not lose the finished ones."""
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(BASE_SEED, index)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_trials(workers, checkpoint_dir):
    """Records of the gate trials in index order; finished trials in ``checkpoint_dir`` are reused."""
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = [checkpoint_dir / f"trial_{i:03d}.json" for i in range(TRIALS)]
    pending = [i for i, path in enumerate(paths) if not path.exists()]
    print(f"{TRIALS - len(pending)} of {TRIALS} trials already recorded", flush=True)
    start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(_record_trial, paths[i], i): i for i in pending}
        for done, job in enumerate(as_completed(jobs), start=1):
            job.result()  # raises if the trial failed
            print(f"{time.strftime('%H:%M:%S')} trial {jobs[job]} recorded, {done} of {len(pending)}, "
                  f"{time.perf_counter() - start:.0f} s", flush=True)
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths]


def _largest(values):
    """Largest absolute component per record; None (no covariance) counts as infinite."""
    return [math.inf if v is None else max(abs(x) for x in (v.values() if isinstance(v, dict) else v)) for v in values]


def score(tr):
    fits = [r["fits"][s] for r in tr for s in STARTS]
    displaced = [p for r in tr for p in (r["displaced"] or [])]
    agreement = _largest([r["b_minus_a_sigma"] for r in tr])
    newton_displaced = [v for v, p in zip(_largest([p["newton_step_sigma"] for p in displaced]), displaced)
                        if p["newton_step_sigma"] is not None]
    converged, agree = sum(f["converged"] for f in fits), sum(d <= AGREEMENT_LIMIT_SIGMA for d in agreement)
    rejected = sum(not p["converged"] for p in displaced)
    gates = {
        "G1": {"converged": converged, "of": 2 * TRIALS, "pass": converged == len(fits) == 2 * TRIALS},
        "G2": {"agree": agree, "of": TRIALS, "largest_difference_sigma": max(agreement),
               "pass": agree == len(tr) == TRIALS},
        "G3": {"rejected": rejected, "of": 4 * TRIALS, "pass": rejected == len(displaced) == 4 * TRIALS}}
    evaluations = [f["evaluations"] for f in fits]
    return {
        "trials": len(tr), "gates": gates,
        "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
        "optimiser_flag_failures": sum(not f["optimiser_flag"] for f in fits),
        "wald_coverage_start_a": {n: sum(_covered(r["fits"]["A"]["wald_interval_95"][n], true) for r in tr)
                                  for n, true in zip(NAMES, (1.0, Q_TRUE))},
        "largest_newton_step_sigma": max(_largest([f["newton_step_sigma"] for f in fits])),
        "largest_newton_step_sigma_step_1e-2": max(_largest([f["newton_step_sigma_step_1e-2"] for f in fits])),
        "displaced_newton_step_sigma_min_max": [min(newton_displaced), max(newton_displaced)],
        "displaced_without_positive_definite_information": len(displaced) - len(newton_displaced),
        "optimiser_messages": {m: sum(f["message"].split("optimiser: ")[1] == m for f in fits)
                               for m in sorted({f["message"].split("optimiser: ")[1] for f in fits})},
        "evaluations_median_max": [float(np.median(evaluations)), max(evaluations)],
        "fit_wall_s_median_max": [float(np.median([f["fit_wall_s"] for f in fits])), max(f["fit_wall_s"] for f in fits)],
        "trial_wall_s_median_max": [float(np.median([r["trial_wall_s"] for r in tr])), max(r["trial_wall_s"] for r in tr)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="seed 1, trial 0; prints the record, no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    if args.smoke:
        print(json.dumps(trial(1, 0), indent=1))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    records = run_trials(args.workers, CHECKPOINTS / source["git_commit"])
    raw = {"base_seed": BASE_SEED, "q_true_m2_s3": Q_TRUE, "start_b": START_B, "workers": args.workers,
           "trials": records, "source": source, "source_at_end": source_revision(), "packages": package_versions()}
    out = {"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": score(records), "raw": raw}
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["scores"], indent=1))


if __name__ == "__main__":
    main()
