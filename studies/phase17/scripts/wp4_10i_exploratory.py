"""WP4.10-I development measurements: the M2 handoff at production defaults and scope.

Spent seeds only (WP4.10-R confirmation base 41005); nothing here is a verdict.
The prototype extends the WP4.10-R study solver in three ways:

* a rejected step whose whole undamped correction is at most 0.1 posterior sigma
  ends the fit as stationary (threshold ``estimators.STATIONARITY_DECREMENT_TOL``);
* the fit and the arc-to-arc propagation use rtol/atol of at most 1e-11/1e-12;
* measurement biases are appended to the unknowns, and the 3-sigma rejection mask
  is fixed during one fit and renewed between fits.

    python studies/phase17/scripts/wp4_10i_exploratory.py --trials 36 --long-trials 18

Units: m, m/s, rad, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np

import lunar_od as lod
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10r_formal_handoff as study
import wp4_10r_map_core as mapcore
from lunar_od import estimators as est_mod
from lunar_od import scenarios as sc
from lunar_od.dynamics import propagate_augmented_state
from lunar_od.measurements import compute_position_residuals_analytic
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.q_tuning import Q_TUNING_DEFAULT_CASES
from lunar_od.run_provenance import source_revision

OUT = base.RESULTS / "wp4_10i_formal_handoff_exploratory.json"
SPENT_BASE, BOOTSTRAP_SEED = 41005, 41007
QSMALL = next(c.covariance for c in Q_TUNING_DEFAULT_CASES if c.label == "Qsmall")
DEFAULTS = {"rtol": 1e-10, "atol": 1e-11, "max_iter": 10}       # thesis_matrix THESIS_*
CAP = (1e-11, 1e-12)
BIAS_SIGMA = np.array([100.0, 1e-2, np.deg2rad(0.05), np.deg2rad(0.05)])  # production bias prior
OUTLIER_FRACTION, OUTLIER_SIGMAS, MASK_ROUNDS = 0.03, (6.0, 20.0), 10
WEIGHTS = {"position": est_mod._position_weight_diagonal, "range_rate": est_mod._range_rate_weight_diagonal,
           "two_way_range": est_mod._two_way_range_weight_diagonal}
Case = tuple[dict[str, Any], dict[str, Any], str]


def cases() -> dict[str, Case]:
    """Scenario, estimator settings and arc-1 estimator of every measured configuration."""
    s = study.load_spec()["design"]["scenarios"]
    s1, s2, s3 = s["S1_RANGE_RATE"], s["S2_POSITION"], s["S3_HELD_OUT"]
    long = {**s1, "arcs": 112}
    loose = {**DEFAULTS, "rtol": 1e-9, "atol": 1e-10}
    return {
        "P1_srif": (s1, DEFAULTS, "srif"), "P2_srif": (s2, DEFAULTS, "srif"), "P3_srif": (s3, DEFAULTS, "srif"),
        "P4_two_way_range": ({**s1, "measurement_type": "two_way_range"}, DEFAULTS, "srif"),
        "P5_global_bias": ({**s1, "bias": True}, DEFAULTS, "srif"),
        "P6_outliers": ({**s1, "outliers": True}, DEFAULTS, "srif"),
        "P7_112_arcs_bls": (long, DEFAULTS, "bls_lm"),
        "P1_bls_10_iterations": (s1, DEFAULTS, "bls_lm"),
        "P1_bls_200_iterations": (s1, {**DEFAULTS, "max_iter": 200}, "bls_lm"),
        "P3_bls_10_iterations": (s3, DEFAULTS, "bls_lm"),
        "P3_rtol_1e-9": (s3, loose, "srif"), "P3_rtol_1e-9_no_cap": (s3, {**loose, "cap": False}, "srif"),
    }


def map_fit(model: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]], r: np.ndarray,
            start: np.ndarray) -> mapcore.MapFit:
    """``wp4_10r_map_core.map_fit`` plus the stationarity stop on a rejected step."""
    def linearise(z: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        e, design = model(z)
        rhs = np.concatenate([e, -r @ z])
        return np.vstack([design, r]), rhs, float(rhs @ rhs)

    z, damping, rejected, converged, decrement = np.array(start, float), 0.0, 0, False, np.inf
    a, b, cost = linearise(z)
    iteration = 0
    for iteration in range(1, 41):
        size = np.linalg.norm(a, axis=0)
        decrement = float(np.linalg.norm(a / size @ np.linalg.lstsq(a / size, b, rcond=None)[0]))
        if decrement <= 0.01:
            converged = True
            break
        rows = np.vstack([a / size, np.sqrt(damping) * np.eye(z.size)])
        step = np.linalg.lstsq(rows, np.concatenate([b, np.zeros(z.size)]), rcond=None)[0] / size
        trial = linearise(z + step)
        if trial[2] < cost:
            z, (a, b, cost) = z + step, trial
            damping = damping / mapcore.LAMBDA_FACTOR if damping > mapcore.LAMBDA_FIRST else 0.0
            continue
        rejected += 1
        if decrement <= est_mod.STATIONARITY_DECREMENT_TOL:
            converged = True
            break
        damping = max(mapcore.LAMBDA_FIRST, damping * mapcore.LAMBDA_FACTOR)
        if damping > mapcore.LAMBDA_MAX:
            break
    size = np.linalg.norm(a, axis=0)
    inverse = np.linalg.inv(np.linalg.qr(a / size, mode="r")) / size[:, None]
    return mapcore.MapFit(z, inverse @ inverse.T, cost, converged, iteration, rejected, decrement)


def whitened_model(forces: tuple[Any, ...], kind: str, arc: Any, reference: np.ndarray, weights: np.ndarray,
                   tol: tuple[float, float]) -> Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]:
    """Whitened residual and design in (orbit-frame coordinates, bias change) about ``reference``."""
    t_s, obs = np.asarray(arc.t_pass_s, float), np.asarray(arc.obs_data, float)
    nb, root_w = reference.size - 6, np.sqrt(weights)
    bias_cfg = est_mod._resolve_range_rate_bias_config(6 + nb, 6, len(arc.pass_geo.stations), None)

    def model(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x = mapcore.orbit_frame_state(z[:6], reference[:6])
        history = propagate_augmented_state(
            t_s, np.concatenate([x, np.eye(6).reshape(-1, order="F")]), *forces, rtol=tol[0], atol=tol[1])
        if kind == "position":
            _, h, local = compute_position_residuals_analytic(history[:, :6], obs, arc.pass_geo)
            design = est_mod._position_initial_state_jacobian(obs, history, local, arc.pass_geo)
            residual = est_mod._position_residual_from_h(obs, h)
        elif kind == "two_way_range":
            h, design = est_mod._two_way_nominal_and_jacobian(obs, arc.pass_geo, history)[:2]
            residual = est_mod._two_way_range_residual_from_h(obs, h)
        else:
            h, design = est_mod._range_rate_nominal_and_initial_jacobian(
                t_s, obs, x, arc.pass_geo, *forces, history, *tol)
            h = est_mod._apply_range_rate_bias(h, obs, reference[6:] + z[6:], bias_cfg)
            residual = est_mod._range_rate_residual_from_h(obs, h)
        design = design @ mapcore.orbit_frame_state_jacobian(z[:6], reference[:6])
        if nb:
            design = np.hstack([design, est_mod._range_rate_bias_jacobian(obs, bias_cfg)])
        return root_w * residual, root_w[:, None] * design

    return model


def _to_state(xi: np.ndarray, reference: np.ndarray) -> np.ndarray:
    out = np.eye(reference.size)
    out[:6, :6] = mapcore.orbit_frame_state_jacobian(xi[:6], reference[:6])
    return out


def fit_arc(forces: tuple[Any, ...], scenario: dict[str, Any], arc: Any, x0: np.ndarray, p0: np.ndarray,
            tol: tuple[float, float]) -> tuple[np.ndarray, np.ndarray, bool, int, int]:
    """M2 estimate of one arc: state (and bias), covariance, converged, iterations, rejected steps."""
    to_xi = np.linalg.inv(_to_state(np.zeros(6), x0))
    r = core.equilibrated_sqrt_information(to_xi @ p0 @ to_xi.T)
    kind, robust = scenario["measurement_type"], bool(scenario.get("outliers"))
    full = WEIGHTS[kind](np.asarray(arc.obs_data, float), arc.pass_geo)
    weights, start, iterations, rejected, stable = full, np.zeros(x0.size), 0, 0, False
    for _ in range(MASK_ROUNDS):
        fit = map_fit(whitened_model(forces, kind, arc, x0, weights, tol), r, start)
        iterations, rejected, start = iterations + fit.iterations, rejected + fit.rejected, fit.xi
        if not robust:
            stable = True
            break
        whitened, _ = whitened_model(forces, kind, arc, x0, full, tol)(fit.xi)
        renewed, _, _ = est_mod._robust_weight_diagonal(
            full, whitened / np.sqrt(full), 3, enabled=True, outlier_sigma=3.0, max_outlier_fraction=0.3)
        if np.array_equal(renewed, weights):
            stable = True
            break
        weights = renewed
    x = np.concatenate([mapcore.orbit_frame_state(fit.xi[:6], x0[:6]), x0[6:] + fit.xi[6:]])
    to_state = _to_state(fit.xi, x0)
    return x, to_state @ fit.covariance @ to_state.T, fit.converged and stable, iterations, rejected


def corrupt(scenario: dict[str, Any], arcs: tuple[Any, ...], seed: int) -> None:
    """Add one constant global bias, or independent outliers, to the simulated measurements."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, 9]))
    if scenario.get("bias"):
        bias = BIAS_SIGMA * rng.standard_normal(4)
        for arc in arcs:
            arc.obs_data[:, 1:5] += bias
    if scenario.get("outliers"):
        for arc in arcs:
            sigma = 1.0 / np.sqrt(WEIGHTS["range_rate"](arc.obs_data, arc.pass_geo)).reshape(-1, 4)
            hit = rng.random(sigma.shape) < OUTLIER_FRACTION
            arc.obs_data[:, 1:5] += (hit * sigma * rng.choice([-1.0, 1.0], sigma.shape)
                                     * rng.uniform(*OUTLIER_SIGMAS, sigma.shape))


def run_trial(job: tuple[str, Case, int, str]) -> dict[str, np.ndarray]:
    """One chain of arcs. Variants: M2, A (today's formal handoff), H (hot start without a prior)."""
    name, (scenario, est, estimator), seed, variant = job
    setup = base._setup(name, scenario)
    eph, arcs = setup["ephemeris"], base._arcs(setup, scenario, seed)
    corrupt(scenario, arcs, seed)
    forces = (*setup["mu"], eph.earth_position, eph.sun_position)
    tol = (est["rtol"], est["atol"])
    if variant == "M2" and est.get("cap", True):
        tol = (min(tol[0], CAP[0]), min(tol[1], CAP[1]))
    options = {k: est[k] for k in ("rtol", "atol", "max_iter")}
    if scenario.get("outliers"):
        options["robust_outlier_rejection"] = True
    production = getattr(lod, f"estimate_{scenario['measurement_type']}_{estimator}")
    x0 = np.concatenate([arcs[0].truth_state_history_mci[0, :6] + base._cold_start(seed),
                         np.zeros(4 if scenario.get("bias") else 0)])
    out: dict[str, list[Any]] = {k: [] for k in ("nees", "error", "converged", "iterations", "rejected")}
    prior: dict[str, np.ndarray] = {}
    p0 = np.zeros(0)
    for k, arc in enumerate(arcs):
        if k and variant == "M2":
            x, p, good, iterations, rejected = fit_arc(forces, scenario, arc, x0, p0, tol)
        else:
            x, reason, stats = production(arc.t_pass_s, arc.obs_data, x0, arc.pass_geo, *forces,
                                          return_posterior=True, **options, **prior)
            p, good = np.asarray(stats.posterior_covariance), reason in ("Converged", "J-Stab")
            iterations, rejected = stats.iterations, 0
        truth = arc.truth_state_history_mci[0, :6]
        out["nees"].append(core.orbit_frame_nees(x[:6], truth, p[:6, :6]) / 6.0)
        out["error"].append(x[:6] - truth)
        for key, value in (("converged", good), ("iterations", iterations), ("rejected", rejected)):
            out[key].append(value)
        if k + 1 == len(arcs):
            break
        x1, p0 = sc._propagate_formal_handoff(x[:6], p, float(arc.t_pass_s[0]), float(arcs[k + 1].t_pass_s[0]),
                                              *forces, None, rtol=tol[0], atol=tol[1])
        x0, prior = np.concatenate([x1, x[6:]]), {"prior_covariance": p0} if variant == "A" else {}
        if variant == "M2":
            p0[:6, :6] += QSMALL
    return {key: np.asarray(value) for key, value in out.items()}


def summarise(rows: list[dict[str, np.ndarray]]) -> tuple[dict[str, Any], np.ndarray]:
    r = {key: np.stack([row[key] for row in rows]) for key in rows[0]}
    per_arc, rms = r["nees"].mean(axis=0), base._rms_position(r)
    return {"trials": len(rows), "arc_1_nees_over_6": float(per_arc[0]),
            "max_nees_over_6": float(per_arc[1:].max()), "max_at_arc": int(per_arc[1:].argmax()) + 2,
            "mean_nees_over_6": float(per_arc[1:].mean()),
            "converged_fraction_worst_arc": float(r["converged"][:, 1:].mean(axis=0).min()),
            "converged_fraction": float(r["converged"][:, 1:].mean()),
            "iterations_max": int(r["iterations"][:, 1:].max()), "rejected_steps": int(r["rejected"].sum()),
            "rms_position_m_median": float(np.median(rms))}, rms


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--trials", type=int, default=36)
    parser.add_argument("--long-trials", type=int, default=18)
    parser.add_argument("--workers", type=int, default=9)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    record: dict[str, Any] = {
        "id": "WP4.10-I-FORMAL-HANDOFF-PRODUCTION", "verdict": "NOT_A_VERDICT (development, spent seeds)",
        "seed_base": SPENT_BASE, "provenance": source_revision(base.ROOT), "cases": {}}
    boot = dict(seed=BOOTSTRAP_SEED, resamples=10000, confidence=0.95)
    with ProcessPoolExecutor(args.workers) as pool:
        for name, case in cases().items():
            trials = args.long_trials if case[0]["arcs"] > 12 else args.trials
            seeds = [t.seed for t in make_trial_specs(trials, SPENT_BASE)]
            results, rms = {}, {}
            for variant in ("M2", "A", "H"):
                jobs = [(name, case, seed, variant) for seed in seeds]
                results[variant], rms[variant] = summarise(list(pool.map(run_trial, jobs)))
            for other in ("A", "H"):
                results[f"rms_ratio_M2_to_{other}"] = core.accuracy_ratio_upper(rms["M2"], rms[other], **boot)
            record["cases"][name] = {"estimator": case[2], "settings": case[1], **results}
            args.out.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
            print(name, json.dumps(results), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
