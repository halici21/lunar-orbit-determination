"""EU M2 noise MLE study: recovery and interval coverage of a known SNC PSD and measurement-noise scale.

Predeclaration: ``studies/phase17/configs/eu_m2_noise_mle_predeclaration.json``. The gate seed runs only when
that file says ``APPROVED_BY_OWNER``. Synthetic Level-0 data only; no LRO data is read.

Truth: the F4 G3 lunar arc (``tests.test_ekf_smoother._arc('position', 3601 s)``) with a known continuous
white acceleration of PSD ``Q_TRUE_M2_S3`` added per 60 s step as ``w_k ~ N(0, Q_d)``,
``Q_d = filters.discretize_white_acceleration_process_noise(Q_TRUE, 60 s)``, the same discretisation the
filter uses, so the filter model is correctly specified. Measurement noise is the station sigma
(``r_scale = 1``).

Per trial: ``noise_mle.fit_noise_mle`` of (``r_scale``, ``snc_psd_m2_s3``) on the CKF3 SR-UKF
(``point_rule='cubature3'``, EU M5 PASS); final-epoch NEES of the filter at the MLE, at the true values and at
the 4-case ``q_tuning`` grid case with the largest log-likelihood (r_scale 1). The first ``PROFILE_TRIALS``
trials also get the ``snc_psd_m2_s3`` profile likelihood.

Execution: the trials are independent (one ``SeedSequence`` per trial index), so they run in worker processes
with one BLAS thread each. Every finished trial is written to ``studies/phase17/generated/eu_m2_noise_mle/<commit>/``
(gitignored); a restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m2_noise_mle.py --pilot 1e-10 1e-9 1e-8   # seed 1, one trial per value
    python studies/phase17/scripts/eu_m2_noise_mle.py --workers 8                # gate run
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):  # read when NumPy is imported
    os.environ[_name] = "1"

import numpy as np  # noqa: E402
from scipy.stats import binom  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from lunar_od.diagnostics import chi_square_average_interval  # noqa: E402
from lunar_od.dynamics import propagate_augmented_state  # noqa: E402
from lunar_od.filters import (  # noqa: E402
    UnscentedTransformConfig,
    discretize_white_acceleration_process_noise,
    run_lunar_ukf,
)
from lunar_od.innovation_likelihood import ukf_innovation_log_likelihood  # noqa: E402
from lunar_od.noise_mle import NoiseParameter, fit_noise_mle, lunar_ukf_log_likelihood, profile_likelihood  # noqa: E402
from lunar_od.q_tuning import default_process_noise_cases  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from tests.test_ekf_smoother import MU_MOON, _add_noise, _arc, _earth, _sun  # noqa: E402
from tests.test_filters import _build_clean_position_observations  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m2_noise_mle_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m2_noise_mle.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m2_noise_mle"
BASE_SEED = 20261210
TRIALS = 100
PROFILE_TRIALS = 10
TOL = dict(rtol=1e-12, atol=1e-13)
P0 = np.diag([200.0**2] * 3 + [0.2**2] * 3)
FTOL = 1e-12  # the stopping tolerance of the predeclared run; EU M2b moved the library default above round-off
CKF3 = UnscentedTransformConfig(point_rule="cubature3")
PARAMETERS = (NoiseParameter("r_scale", 0.5, 1e-2, 1e2), NoiseParameter("snc_psd_m2_s3", 1e-10, 1e-14, 1e-4, "m^2/s^3"))


def _truth(x0, t, q_true, rng):
    truth = [x0]
    for t0, t1 in zip(t[:-1], t[1:]):
        aug = np.concatenate([truth[-1], np.eye(6).reshape(-1, order="F")])
        x = propagate_augmented_state(np.array([t0, t1]), aug, MU_MOON, 0.0, 0.0, _earth, _sun, **TOL)[-1, :6]
        q_d = discretize_white_acceleration_process_noise(q_true, t1 - t0)
        truth.append(x + rng.multivariate_normal(np.zeros(6), q_d))
    return np.asarray(truth)


def _nees(args, truth_final, **kw):
    ukf = run_lunar_ukf(*args, config=CKF3, **TOL, **kw)
    e = ukf.final_state - truth_final
    return float(e @ np.linalg.solve(ukf.final_covariance, e)), ukf


def _grid_case(args):
    best = None
    for case in default_process_noise_cases():
        kw = {} if case.covariance is None else {"process_noise": case.covariance, "process_noise_model": "discrete"}
        ll = ukf_innovation_log_likelihood(run_lunar_ukf(*args, config=CKF3, **TOL, **kw)).log_likelihood
        if best is None or ll > best[1]:
            best = (case, ll)
    return best


def trial(base_seed, index, q_true, with_profile):
    noise_rng, start_rng, truth_rng = (np.random.default_rng(s)
                                       for s in np.random.SeedSequence([base_seed, index]).spawn(3))
    x0, t, _, geo, _ = _arc("position", duration_s=3601.0)
    truth = _truth(x0, t, q_true, truth_rng)
    obs = _add_noise(_build_clean_position_observations(t, truth, geo), "position", noise_rng)
    guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)
    args = (t, obs, guess, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun)
    fn = lunar_ukf_log_likelihood(args, {"config": CKF3, **TOL})
    start = time.perf_counter()
    fit = fit_noise_mle(fn, PARAMETERS, ftol=FTOL)
    rec = {"trial": index, "estimate": fit.estimate, "log_likelihood": fit.log_likelihood,
           "wald_interval_95": fit.wald_interval_95, "at_bound": fit.at_bound, "converged": fit.converged,
           "evaluations": fit.evaluations, "fit_wall_s": time.perf_counter() - start,
           "sigma_log": None if fit.log_covariance is None else np.sqrt(np.diag(fit.log_covariance)).tolist(),
           "log_likelihood_at_truth": fn({"r_scale": 1.0, "snc_psd_m2_s3": q_true})}
    s = math.sqrt(fit.estimate["r_scale"])
    geo_hat = dataclasses.replace(geo, stations=tuple(
        dataclasses.replace(st, sigma_range_m=st.sigma_range_m * s, sigma_angle_rad=st.sigma_angle_rad * s)
        for st in geo.stations))
    args_hat = (t, obs, guess, P0, geo_hat, MU_MOON, 0.0, 0.0, _earth, _sun)
    cont = {"process_noise_model": "continuous_white_acceleration"}
    rec["nees_at_mle"] = _nees(args_hat, truth[-1], process_noise=fit.estimate["snc_psd_m2_s3"], **cont)[0]
    rec["nees_at_truth"] = _nees(args, truth[-1], process_noise=q_true, **cont)[0]
    case, ll = _grid_case(args)
    kw = {} if case.covariance is None else {"process_noise": case.covariance, "process_noise_model": "discrete"}
    rec["grid_case"], rec["grid_log_likelihood"] = case.label, ll
    rec["nees_at_grid"] = _nees(args, truth[-1], **kw)[0]
    if with_profile:
        prof = profile_likelihood(fn, PARAMETERS, fit, "snc_psd_m2_s3", span_log=6.0, points_per_side=6, ftol=FTOL)
        rec["profile"] = {"label": prof.label, "interval_95": prof.interval_95}
    return rec


def _record_trial(path, *trial_args):
    """Run one trial in the worker and write its record, so one failed trial does not lose the finished ones."""
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(*trial_args)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_trials(base_seed, trials, profile_trials, q_true, workers, checkpoint_dir):
    """Records of trials 0..trials-1 in index order; finished trials in ``checkpoint_dir`` are reused."""
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = [checkpoint_dir / f"trial_{i:03d}.json" for i in range(trials)]
    pending = [i for i, path in enumerate(paths) if not path.exists()]
    print(f"{trials - len(pending)} of {trials} trials already recorded", flush=True)
    start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(_record_trial, paths[i], base_seed, i, q_true, i < profile_trials): i for i in pending}
        for done, job in enumerate(as_completed(jobs), start=1):
            job.result()  # raises if the trial failed
            print(f"{time.strftime('%H:%M:%S')} trial {jobs[job]} recorded, {done} of {len(pending)}, "
                  f"{time.perf_counter() - start:.0f} s", flush=True)
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths]


def _covered(interval, value):
    return interval is not None and interval[0] is not None and interval[1] is not None \
        and interval[0] <= value <= interval[1]


def binomial_acceptance(n, p=0.95, alpha=0.01):
    """Two-sided (1 - alpha) acceptance region of the covering count under Binomial(n, p)."""
    ks = [k for k in range(n + 1) if binom.cdf(k, n, p) > alpha / 2 and binom.sf(k - 1, n, p) > alpha / 2]
    return min(ks), max(ks)


def score(raw, q_true):
    tr = raw["trials"]
    n = len(tr)
    acc = binomial_acceptance(n)
    cover = {"r_scale": sum(_covered(r["wald_interval_95"]["r_scale"], 1.0) for r in tr),
             "snc_psd_m2_s3": sum(_covered(r["wald_interval_95"]["snc_psd_m2_s3"], q_true) for r in tr)}
    res = {"trials": n, "converged": sum(r["converged"] for r in tr),
           "at_bound": {k: sum(r["at_bound"][k] for r in tr) for k in ("r_scale", "snc_psd_m2_s3")},
           "wald_coverage_count": cover, "acceptance_region_99": acc,
           "median_estimate": {k: float(np.median([r["estimate"][k] for r in tr])) for k in ("r_scale", "snc_psd_m2_s3")},
           "median_log_error": {k: float(np.median([math.log(r["estimate"][k] / v) for r in tr]))
                                for k, v in (("r_scale", 1.0), ("snc_psd_m2_s3", q_true))}}
    for key in ("nees_at_mle", "nees_at_truth", "nees_at_grid"):
        v = float(np.mean([r[key] for r in tr]))
        lo, hi = chi_square_average_interval(6, n, confidence=0.99)
        res[key.replace("nees", "anees")] = {"value": v, "interval_99": (lo, hi), "inside_99": bool(lo < v < hi)}
    res["grid_case_counts"] = {c: sum(r["grid_case"] == c for r in tr) for c in sorted({r["grid_case"] for r in tr})}
    prof = [r["profile"] for r in tr if "profile" in r]
    res["profile"] = {"trials": len(prof), "labels": {lab: sum(p["label"] == lab for p in prof) for lab in
                                                      ("identified", "practically_nonidentifiable", "flat")},
                      "lr_coverage_count": sum(_covered(p["interval_95"], q_true) for p in prof)}
    res["G1_pass"] = res["converged"] == n
    res["G2_pass"] = all(acc[0] <= c <= acc[1] for c in cover.values())
    res["G3_pass"] = res["anees_at_mle"]["inside_99"]
    res["verdict"] = "PASS" if res["G1_pass"] and res["G2_pass"] and res["G3_pass"] else "FAIL"
    return res


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pilot", type=float, nargs="+", help="seed 1, one trial per q_true; no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    if args.pilot:
        for q in args.pilot:
            r = trial(1, 0, q, with_profile=False)
            print(json.dumps({"q_true": q, "estimate": r["estimate"], "sigma_log": r["sigma_log"],
                              "at_bound": r["at_bound"], "evaluations": r["evaluations"],
                              "fit_wall_s": round(r["fit_wall_s"], 1)}))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    q_true = float(decl["data"]["q_true_m2_s3"])
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    raw = {"base_seed": BASE_SEED, "q_true_m2_s3": q_true, "workers": args.workers,
           "trials": run_trials(BASE_SEED, TRIALS, PROFILE_TRIALS, q_true, args.workers,
                                CHECKPOINTS / source["git_commit"])}
    raw["source"], raw["source_at_end"], raw["packages"] = source, source_revision(), package_versions()
    out = {"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": score(raw, q_true), "raw": raw}
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["scores"], indent=1))


if __name__ == "__main__":
    main()
