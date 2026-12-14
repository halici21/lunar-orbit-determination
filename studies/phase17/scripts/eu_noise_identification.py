"""EU M2-M4 joint study: do the noise estimators stay honest when process noise, a bias and heavy tails act together?

EU M2, M3 and M4 each tested one estimator with only its own noise source present. Here every trial draws one truth
with white-acceleration process noise (q = 1e-8 m^2/s^3) and one set of position measurements (range, azimuth,
elevation; the arc of EU M2: 1 h, 61 epochs, 3 stations) and gives the same data to the three estimators:

* M2 (``noise_mle.lunar_ukf_log_likelihood``): ``r_scale`` and q from the Gaussian innovation likelihood of a plain
  CKF3 UKF;
* M3 (``bias_process_fit``): sigma_bias, tau and sigma_white from the post-fit residuals of BLS-LM with white
  weights, and a test for time correlation (pure bias against white noise, tau at its lower bound of 3 s);
* M4 (``student_t_dof``): s and nu from the innovations of a robust CKF3 UKF with nu = 5 and the true q.

Measurement noise in station sigmas: an Ornstein-Uhlenbeck bias per station and component (sigma 1, tau 600 s, the
EU M3 cell C3) when the cell has one, plus a white part with unit scale (Gaussian, or Student-t with nu = 5 as in the
EU M4 cell T5). Cells: J0 (white Gaussian), JB (bias + Gaussian), JH (t5), JBH (bias + t5).

Plan and gates: studies/phase17/configs/eu_noise_identification_predeclaration.json. The gate seed runs only after the
owner approved that file; ``--pilot`` uses another seed and is not evidence.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eu_m2_noise_mle import CKF3, MU_MOON, P0, ROOT, TOL, _arc, _earth, _sun, _truth  # noqa: E402  (one BLAS thread)
from eu_m3_bias_process import residuals_and_partials  # noqa: E402
from eu_m3_bias_process import draw_noise as _ou_bias  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import binom, fisher_exact  # noqa: E402

from lunar_od.bias_process_fit import (  # noqa: E402
    BIAS_PROCESS_PARAMETERS, WHITE_PART_LIMIT, bias_process_log_likelihood, fit_bias_process,
)
from lunar_od.estimators import estimate_position_bls_lm  # noqa: E402
from lunar_od.filters import UKFAdaptiveConfig, run_lunar_ukf  # noqa: E402
from lunar_od.geometry import wrap_to_pi  # noqa: E402
from lunar_od.measurements import measurement_sigma_vector  # noqa: E402
from lunar_od.noise_mle import NoiseParameter, fit_noise_mle, lunar_ukf_log_likelihood  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from lunar_od.student_t_dof import (  # noqa: E402
    LR_LIMIT_95, fit_student_t_dof, likelihood_ratio_statistic, robust_ukf_components,
)
from tests.test_filters import _build_clean_position_observations  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_noise_identification_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_noise_identification.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_noise_identification"
BASE_SEED, PILOT_SEED = 20261221, 13
TRIALS, PILOT_TRIALS = 100, 8
Q_M2_S3 = 1e-8
TAU_S, DOF = 600.0, 5.0
CELLS = {"J0": {"bias": False, "heavy": False}, "JB": {"bias": True, "heavy": False},
         "JH": {"bias": False, "heavy": True}, "JBH": {"bias": True, "heavy": True}}
M2_PARAMETERS = (NoiseParameter("r_scale", 0.5, 1e-2, 1e2), NoiseParameter("snc_psd_m2_s3", 1e-10, 1e-14, 1e-4, "m^2/s^3"))
#: tau of the white-noise model of the correlation test: the lower bound of tau; exp(-60 s / 3 s) = 2e-9
TAU_WHITE_S = BIAS_PROCESS_PARAMETERS[1].lower


def draw_noise(rng, times, groups, cell):
    """Noise in station sigmas: the OU bias of EU M3 (if any), then a white part with unit scale."""
    bias = _ou_bias(rng, times, groups, {"sigma_bias": 1.0 if CELLS[cell]["bias"] else 0.0, "tau_s": TAU_S,
                                         "sigma_white": 0.0})
    white = rng.standard_normal(times.size)
    if CELLS[cell]["heavy"]:
        white = white / np.sqrt(rng.chisquare(DOF, times.size) / DOF)
    return bias + white


def _m2(args):
    fit = fit_noise_mle(lunar_ukf_log_likelihood(args, {"config": CKF3, **TOL}), M2_PARAMETERS)
    interval = fit.wald_interval_95["snc_psd_m2_s3"]
    return {"estimate": fit.estimate, "wald_interval_95": fit.wald_interval_95, "converged": fit.converged,
            "at_bound": fit.at_bound, "evaluations": fit.evaluations,
            "q_covered": bool(fit.converged and interval is not None and interval[0] <= Q_M2_S3 <= interval[1])}


def _m3(t, obs, x0, geo, sigma, times, groups, cell):
    x, status, _ = estimate_position_bls_lm(t, obs, x0, geo, MU_MOON, 0.0, 0.0, _earth, _sun, return_posterior=True,
                                            **TOL)
    residual, partials = residuals_and_partials("position", x, t, obs, geo, sigma)
    fit = fit_bias_process(times, residual, partials, groups)
    function = bias_process_log_likelihood(times, residual, partials, groups)
    white = fit_noise_mle(lambda theta: function({**theta, "tau_s": TAU_WHITE_S}), BIAS_PROCESS_PARAMETERS[:1])
    record = {"status": status, "white_part_statistic": fit.white_part_statistic,
              "white_part_found": fit.white_part_statistic > WHITE_PART_LIMIT,
              "correlation_statistic": 2.0 * (fit.bias.log_likelihood - white.log_likelihood),
              "converged": bool(fit.bias.converged and white.converged)}
    for name, result in (("bias", fit.bias), ("bias_and_white", fit.bias_and_white)):
        record[name] = {"estimate": result.estimate, "converged": result.converged, "at_bound": result.at_bound}
    if CELLS[cell]["bias"]:
        record["bias_and_white"]["lr_at_truth"] = _profile_lr_at_truth(function, fit.bias_and_white)
    return record


def _profile_lr_at_truth(function, fit):
    """``2 (l_max - l_profile(truth))`` for sigma_bias and tau_s of the bias-and-white model.

    The profile refits every other parameter, sigma_white included, as EU M3 did for its cell C3 (``_lr_at_truth``
    with all three parameters). The white part has no single true value here (Gaussian or t5, plus the process
    noise), so it gets no ratio of its own.
    """
    out = {}
    for name, value in (("sigma_bias", 1.0), ("tau_s", TAU_S)):
        rest = [p for p in BIAS_PROCESS_PARAMETERS if p.name != name]
        fixed = fit_noise_mle(lambda theta, name=name, value=value: function({**theta, name: value}), rest)
        out[name] = 2.0 * (fit.log_likelihood - fixed.log_likelihood)
    return out


def _m4(t, obs, start, geo, sigma):
    adaptive = UKFAdaptiveConfig(robust_measurement_update=True, robust_student_t_dof=DOF)
    robust = run_lunar_ukf(t, obs, start, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun, config=CKF3,
                           process_noise=Q_M2_S3, process_noise_model="continuous_white_acceleration",
                           adaptive_config=adaptive, **TOL)
    per_epoch = sigma.reshape(-1, 3)
    components = robust_ukf_components(robust, np.array([np.diag(per_epoch[i] ** 2) for i in robust.obs_indices]))
    fit = fit_student_t_dof(components, intervals=False)
    return {"scale": fit.scale, "dof": fit.dof, "converged": fit.converged, "dof_at_upper_bound": fit.dof_at_upper_bound,
            "tail_statistic": fit.tail_statistic, "heavy_tails": fit.heavy_tails,
            "lr_nu_at_5": likelihood_ratio_statistic(components, fit, "nu", DOF)}


def trial(base_seed, cell, index):
    clock = time.perf_counter()
    rng = np.random.default_rng([base_seed, list(CELLS).index(cell), index])
    x0, t, _, geo, _ = _arc("position", duration_s=3601.0)
    truth = _truth(x0, t, Q_M2_S3, rng)
    obs = _build_clean_position_observations(t, truth, geo)
    sigma = measurement_sigma_vector(obs, geo, "position")
    times = np.repeat(obs[:, 0], 3)
    groups = np.repeat(obs[:, -2].astype(int), 3) * 3 + np.tile(np.arange(3), len(obs))
    obs[:, 1:4] += (sigma * draw_noise(rng, times, groups, cell)).reshape(-1, 3)
    obs[:, 2], obs[:, 3] = wrap_to_pi(obs[:, 2]), wrap_to_pi(obs[:, 3])
    start = x0 + rng.multivariate_normal(np.zeros(6), P0)
    record = {"cell": cell, "trial": index, "m3": _m3(t, obs, x0, geo, sigma, times, groups, cell),
              "m4": _m4(t, obs, start, geo, sigma)}
    m2_clock = time.perf_counter()
    record["m2"] = _m2((t, obs, start, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun))
    return record | {"m2_wall_s": time.perf_counter() - m2_clock, "wall_s": time.perf_counter() - clock}


def _record_trial(path, *key):
    """Run one trial in the worker and write its record, so one failed trial does not lose the finished ones."""
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(trial(*key)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished trial


def run_all(base_seed, trials, workers, checkpoint_dir):
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = {(base_seed, c, i): checkpoint_dir / f"{c}_{i:03d}.json" for c in CELLS for i in range(trials)}
    pending = [key for key, path in paths.items() if not path.exists()]
    print(f"{len(paths) - len(pending)} of {len(paths)} trials already recorded", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job in [pool.submit(_record_trial, paths[key], *key) for key in pending]:
            job.result()  # raises if the trial failed
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths.values()]


# --- scores -----------------------------------------------------------------------------------------------


def _limits(trials, tests):
    """Binomial limits at 1 % per gate family, Bonferroni over its tests (as declared)."""
    return {"coverage_at_least": int(binom.ppf(0.01 / tests, trials, 0.95)),
            "five_percent_test_at_most": int(binom.isf(0.01 / tests, trials, 0.05)),
            "one_percent_test_at_most": int(binom.isf(0.01 / tests, trials, 0.01))}


def _quantiles(values):
    return [float(v) for v in np.quantile(values, [0.1, 0.5, 0.9])]


def _summary(records):
    """Report-only values of one cell."""
    return {"m2_q_over_truth": _quantiles([r["m2"]["estimate"]["snc_psd_m2_s3"] / Q_M2_S3 for r in records]),
            "m2_r_scale": _quantiles([r["m2"]["estimate"]["r_scale"] for r in records]),
            "m2_converged": sum(r["m2"]["converged"] for r in records),
            "m3_sigma_bias": _quantiles([r["m3"]["bias_and_white"]["estimate"]["sigma_bias"] for r in records]),
            "m3_tau_s": _quantiles([r["m3"]["bias_and_white"]["estimate"]["tau_s"] for r in records]),
            "m3_sigma_white": _quantiles([r["m3"]["bias_and_white"]["estimate"]["sigma_white"] for r in records]),
            "m3_correlation_statistic": _quantiles([r["m3"]["correlation_statistic"] for r in records]),
            "m3_white_part_found": sum(r["m3"]["white_part_found"] for r in records),
            "m4_dof": _quantiles([r["m4"]["dof"] for r in records]),
            "m4_scale": _quantiles([r["m4"]["scale"] for r in records]),
            "median_m2_wall_s": float(np.median([r["m2_wall_s"] for r in records])),
            "median_wall_s": float(np.median([r["wall_s"] for r in records]))}


def score(records, trials):
    """Gates as declared: each estimator honest in every cell where its question is defined."""
    by_cell = {c: [r for r in records if r["cell"] == c] for c in CELLS}
    q_covered = {c: sum(r["m2"]["q_covered"] for r in by_cell[c]) for c in CELLS}
    correlation = {c: sum(r["m3"]["correlation_statistic"] > WHITE_PART_LIMIT for r in by_cell[c]) for c in ("J0", "JH")}
    bias_covered = {f"{c}_{n}": sum(bool(r["m3"]["bias_and_white"]["converged"]
                                         and r["m3"]["bias_and_white"]["lr_at_truth"][n] <= LR_LIMIT_95)
                                    for r in by_cell[c]) for c in ("JB", "JBH") for n in ("sigma_bias", "tau_s")}
    tails = {c: sum(r["m4"]["heavy_tails"] for r in by_cell[c]) for c in ("J0", "JB")}
    dof_covered = {c: sum(bool(r["m4"]["converged"] and r["m4"]["lr_nu_at_5"] <= LR_LIMIT_95) for r in by_cell[c])
                   for c in ("JH", "JBH")}
    g1, g2, g3 = _limits(trials, 4), _limits(trials, 2), _limits(trials, 4)
    g4, g5 = _limits(trials, 2), _limits(trials, 2)
    gates = {
        "G1_m2_q_covered": {"count": q_covered, "at_least": g1["coverage_at_least"],
                            "pass": all(v >= g1["coverage_at_least"] for v in q_covered.values())},
        "G2_m3_no_false_correlation": {"count": correlation, "at_most": g2["five_percent_test_at_most"],
                                       "pass": all(v <= g2["five_percent_test_at_most"] for v in correlation.values())},
        "G3_m3_bias_covered": {"count": bias_covered, "at_least": g3["coverage_at_least"],
                               "pass": all(v >= g3["coverage_at_least"] for v in bias_covered.values())},
        "G4_m4_no_false_heavy_tails": {"count": tails, "at_most": g4["one_percent_test_at_most"],
                                       "pass": all(v <= g4["one_percent_test_at_most"] for v in tails.values())},
        "G5_m4_dof_covered": {"count": dof_covered, "at_least": g5["coverage_at_least"],
                              "pass": all(v >= g5["coverage_at_least"] for v in dof_covered.values())}}
    return {"gates": gates, "verdict": "PASS" if all(g["pass"] for g in gates.values()) else "FAIL",
            "hypotheses": _hypotheses(by_cell, correlation, dof_covered),
            "cells": {c: _summary(v) for c, v in by_cell.items()}}


def _hypotheses(by_cell, correlation, dof_covered):
    """Directional hypotheses H1-H3 as declared (seen in the pilot); they do not enter the verdict."""
    trials = len(by_cell["J0"])
    at_least = int(binom.isf(0.01 / 2, trials, 0.5)) + 1  # binomial(n, 0.5), one-sided 1 % over 2 tests
    raised = {c: sum(r["m2"]["estimate"]["snc_psd_m2_s3"] > Q_M2_S3 for r in by_cell[c]) for c in ("JB", "JBH")}
    table = [[dof_covered[c], len(by_cell[c]) - dof_covered[c]] for c in ("JH", "JBH")]
    p_value = float(fisher_exact(table, alternative="greater").pvalue)
    return {"H1_bias_read_as_process_noise": {"count": raised, "at_least": at_least,
                                              "confirmed": all(v >= at_least for v in raised.values())},
            "H2_process_noise_read_as_bias": {"count": correlation, "at_least": at_least,
                                              "confirmed": all(v >= at_least for v in correlation.values())},
            "H3_bias_hides_heavy_tails": {"table_covered_missed_JH_JBH": table, "p_value": p_value,
                                          "at_most": 0.01, "confirmed": p_value <= 0.01}}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pilot", action="store_true", help=f"seed {PILOT_SEED}, {PILOT_TRIALS} trials per cell; not evidence")
    parser.add_argument("--workers", type=int, default=1, help="worker processes")
    args = parser.parse_args()
    source = source_revision()
    if args.pilot:
        start = time.perf_counter()
        records = run_all(PILOT_SEED, PILOT_TRIALS, args.workers, CHECKPOINTS / f"pilot-{time.strftime('%Y%m%d-%H%M%S')}")
        print(json.dumps(score(records, PILOT_TRIALS) | {"wall_s": time.perf_counter() - start, "source": source},
                         indent=1))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the trial records are keyed by it")
    start = time.perf_counter()
    records = run_all(BASE_SEED, TRIALS, args.workers, CHECKPOINTS / source["git_commit"])
    scores = score(records, TRIALS)
    raw = {"base_seed": BASE_SEED, "trials_per_cell": TRIALS, "cells": CELLS, "q_true_m2_s3": Q_M2_S3,
           "workers": args.workers, "wall_s": time.perf_counter() - start, "trials": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
