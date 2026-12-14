"""WP4.10-R driver: the orbit-frame handoff prior inside one MAP solver.

Predeclaration: ``studies/phase17/configs/wp4_10r_formal_handoff_predeclaration.json``.
Scenarios, variants, seeds, thresholds and the decision rule are read from that file.

    python studies/phase17/scripts/wp4_10r_formal_handoff.py development --trials 8
    python studies/phase17/scripts/wp4_10r_formal_handoff.py confirmation

``development`` uses spent seeds, skips the held-out scenario and never gives a verdict.
``confirmation`` refuses to run until the owner approval is recorded.
Truth, arcs, noise, cold starts and the variants A and H come from the WP4.10 driver.
Units: m, m/s, rad, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np

from lunar_od import estimators
from lunar_od import scenarios as sc
from lunar_od.dynamics import propagate_augmented_state
from lunar_od.measurements import compute_position_residuals_analytic
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.q_tuning import Q_TUNING_DEFAULT_CASES
from lunar_od.run_provenance import source_revision

import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10r_map_core as mapcore

ROOT = base.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_10r_formal_handoff_predeclaration.json"
CANDIDATES = ("M1_MAP", "M2_MAP_QSMALL")
Q_BY_VARIANT = {"M1_MAP": None, "M2_MAP_QSMALL": "Qsmall"}


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def whitened_model(setup: dict[str, Any], scenario: dict[str, Any], est: dict[str, Any], arc: Any,
                   reference: np.ndarray) -> Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]:
    """Whitened residual and design of one arc in orbit-frame coordinates about ``reference``.

    Measurement model, partials and weights are the production ones.
    """
    eph = setup["ephemeris"]
    forces = (*setup["mu"], eph.earth_position, eph.sun_position)
    tol = dict(rtol=est["rtol"], atol=est["atol"])
    t_s, obs = np.asarray(arc.t_pass_s, float), np.asarray(arc.obs_data, float)
    position = scenario["measurement_type"] == "position"
    weights = estimators._position_weight_diagonal if position else estimators._range_rate_weight_diagonal
    root_w = np.sqrt(weights(obs, arc.pass_geo))

    def model(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x = mapcore.orbit_frame_state(xi, reference)
        history = propagate_augmented_state(
            t_s, np.concatenate([x, np.eye(6).reshape(-1, order="F")]), *forces, **tol)
        if position:
            _, h, local = compute_position_residuals_analytic(history[:, :6], obs, arc.pass_geo)
            design = estimators._position_initial_state_jacobian(obs, history, local, arc.pass_geo)
            residual = estimators._position_residual_from_h(obs, h)
        else:
            h, design = estimators._range_rate_nominal_and_initial_jacobian(
                t_s, obs, x, arc.pass_geo, *forces, history, tol["rtol"], tol["atol"])
            residual = estimators._range_rate_residual_from_h(obs, h)
        return root_w * residual, root_w[:, None] * (design @ mapcore.orbit_frame_state_jacobian(xi, reference))

    return model


def prior_factor(covariance: np.ndarray, state: np.ndarray, units: np.ndarray | None = None) -> np.ndarray:
    """Square-root information in orbit-frame coordinates from a Cartesian covariance at ``state``.

    ``units`` gives the factors of the state units of ``covariance`` (1 for m and m/s).
    """
    to_xi = np.linalg.inv(mapcore.orbit_frame_state_jacobian(np.zeros(6), state))
    if units is not None:
        to_xi = to_xi / units[None, :]
    return core.equilibrated_sqrt_information(to_xi @ covariance @ to_xi.T)


def unit_error(covariance: np.ndarray, state: np.ndarray) -> float:
    """G4: largest normalised change of the prior information when P is given in km and mm/s."""
    units = np.array([1e-3] * 3 + [1e3] * 3)
    a = prior_factor(covariance, state)
    b = prior_factor(covariance * np.outer(units, units), state, units)
    a, b = a.T @ a, b.T @ b
    d = np.sqrt(np.diag(a))
    return float(np.max(np.abs(a - b) / d[:, None] / d[None, :]))


def _first_arc(setup: dict[str, Any], scenario: dict[str, Any], est: dict[str, Any], arc: Any,
               seed: int) -> tuple[np.ndarray, np.ndarray, bool]:
    """Cold start without a prior, with the production SRIF."""
    start = arc.truth_state_history_mci[0, :6] + base._cold_start(seed)
    x, good, stats, _ = base._fit("H_HOT", setup, scenario, est, arc, start, {}, "srif")
    return x, np.asarray(stats.posterior_covariance), good


def _restart_difference(model: Any, r: np.ndarray, fit: mapcore.MapFit, est: dict[str, Any], seed: list[int]) -> float:
    """V2b: the same fit from a random draw of the prior, in posterior sigmas."""
    z = np.random.default_rng(np.random.SeedSequence(seed)).standard_normal(6)
    again = mapcore.map_fit(model, r, max_iter=est["max_iter"], tol_sigma=est["tol_sigma"],
                            start=np.linalg.solve(r, z))
    return float(np.max(np.abs(again.xi - fit.xi) / np.sqrt(np.diag(fit.covariance))))


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, str, bool]) -> dict[str, np.ndarray]:
    """One trial, one variant: the chain of arc fits. ``check`` adds the restarts of V2b."""
    name, scenario, est, seed, variant, check = job
    if variant not in CANDIDATES:
        return base.run_trial((name, scenario, est, seed, variant, "srif"))
    setup = base._setup(name, scenario)
    eph, arcs = setup["ephemeris"], base._arcs(setup, scenario, seed)
    out: dict[str, list[Any]] = {k: [] for k in (
        "error", "sigma", "nees", "nees_cartesian", "converged", "iterations", "rejected", "unit_error", "restart")}

    def store(arc: Any, x: np.ndarray, p: np.ndarray, good: bool, iterations: int, rejected: int) -> None:
        truth = arc.truth_state_history_mci[0, :6]
        out["error"].append(x - truth)
        out["sigma"].append(np.sqrt(np.diag(p)))
        out["nees"].append(core.orbit_frame_nees(x, truth, p) / 6.0)
        out["nees_cartesian"].append(core.nees(x - truth, p) / 6.0)
        out["converged"].append(good)
        out["iterations"].append(iterations)
        out["rejected"].append(rejected)

    x, p, good = _first_arc(setup, scenario, est, arcs[0], seed)
    store(arcs[0], x, p, good, 0, 0)
    for k, (previous, arc) in enumerate(zip(arcs, arcs[1:])):
        x0, p0 = sc._propagate_formal_handoff(
            x, p, float(previous.t_pass_s[0]), float(arc.t_pass_s[0]), *setup["mu"],
            eph.earth_position, eph.sun_position, None, rtol=est["rtol"], atol=est["atol"])
        if Q_BY_VARIANT[variant]:
            p0 = p0 + next(c.covariance for c in Q_TUNING_DEFAULT_CASES if c.label == Q_BY_VARIANT[variant])
        r, model = prior_factor(p0, x0), whitened_model(setup, scenario, est, arc, x0)
        fit = mapcore.map_fit(model, r, max_iter=est["max_iter"], tol_sigma=est["tol_sigma"])
        x, to_state = mapcore.orbit_frame_state(fit.xi, x0), mapcore.orbit_frame_state_jacobian(fit.xi, x0)
        p = to_state @ fit.covariance @ to_state.T
        store(arc, x, p, fit.converged, fit.iterations, fit.rejected)
        out["unit_error"].append(unit_error(p0, x0))
        if check:
            out["restart"].append(_restart_difference(model, r, fit, est, [seed, 2, k]))
    return {key: np.asarray(value) for key, value in out.items()}


def first_arc_nees(job: tuple[str, dict[str, Any], dict[str, Any], int]) -> float:
    """V0: orbit-frame NEES/6 of one cold-started arc, before any handoff."""
    name, scenario, est, seed = job
    setup = base._setup(name, scenario)
    arc = base._arcs(setup, scenario, seed)[0]
    x, p, _ = _first_arc(setup, scenario, est, arc, seed)
    return core.orbit_frame_nees(x, arc.truth_state_history_mci[0, :6], p) / 6.0


def solver_difference(job: tuple[str, dict[str, Any], dict[str, Any], int]) -> float:
    """V2a: the study solver without a prior against the production SRIF on arc 1, in sigmas."""
    name, scenario, est, seed = job
    setup = base._setup(name, scenario)
    arc = base._arcs(setup, scenario, seed)[0]
    x, p, _ = _first_arc(setup, scenario, est, arc, seed)
    start = arc.truth_state_history_mci[0, :6] + base._cold_start(seed)
    fit = mapcore.map_fit(whitened_model(setup, scenario, est, arc, start), np.zeros((6, 6)),
                          max_iter=est["max_iter"], tol_sigma=est["tol_sigma"])
    # orbit-frame sigmas at the production estimate: the Cartesian ones hide the tight directions
    g = core.orbit_frame_jacobian(x, x)
    sigma = np.sqrt(np.diag(g @ p @ g.T))
    return float(np.max(np.abs(core.orbit_frame_coordinates(mapcore.orbit_frame_state(fit.xi, start), x)) / sigma))


def equivalence(values: np.ndarray, limits: list[float], z_one_sided: float) -> dict[str, Any]:
    """V0: both one-sided confidence bounds of the mean inside the limits."""
    mean, se = float(values.mean()), float(values.std(ddof=1) / np.sqrt(values.size))
    low, high = mean - z_one_sided * se, mean + z_one_sided * se
    return {"trials": int(values.size), "anees_over_6": mean, "standard_error": se, "bounds": [low, high],
            "limits": limits, "pass": bool(limits[0] <= low and high <= limits[1])}


def evaluate(records: dict[str, dict[str, np.ndarray]], first: np.ndarray, loop_ok: bool, solver: np.ndarray,
             restart: np.ndarray, limits: dict[str, Any]) -> dict[str, Any]:
    """Validity controls and gates of one scenario; records are stacked over trials."""
    rms = {variant: base._rms_position(record) for variant, record in records.items()}
    per_arc = {v: r["nees"][:, 1:].mean(axis=0) for v, r in records.items()}
    arc_converged = {v: r["converged"].mean(axis=0) for v, r in records.items()}
    return {
        "trials": int(records["A_FLOOR_Q0"]["nees"].shape[0]),
        "validity": {
            "V0_arc1": equivalence(first, limits["v0_limits"], limits["v0_z_one_sided"]),
            "V1_loop": {"pass": loop_ok},
            "V2a_solver": {"max_sigma": float(solver.max()), "pass": bool(solver.max() <= limits["v2_sigma_max"])},
            "V2b_restart": {"max_sigma": float(restart.max()), "pass": bool(restart.max() <= limits["v2_sigma_max"])},
        },
        "defect_seen": bool(per_arc["A_FLOOR_Q0"].max() > limits["anees_over_6_per_arc_max"]),
        "variants": {v: {
            "anees_over_6_per_arc": per_arc[v].tolist(),
            "cartesian_anees_over_6_median": float(np.median(r["nees_cartesian"][:, 1:])),
            "rms_position_m_median": float(np.median(rms[v])),
            "converged_fraction_per_arc": arc_converged[v].tolist(),
            "iterations_max": int(r["iterations"].max()) if "iterations" in r else None,
            "rejected_steps": int(r["rejected"].sum()) if "rejected" in r else None} for v, r in records.items()},
        "strict_chi2_interval": list(core.anees_interval(records["A_FLOOR_Q0"]["nees"].shape[0], 6, 0.99)),
        # G5 is the worst arc, not the mean over arcs
        "candidates": {v: core.evaluate_candidate(
            records[v]["nees"][:, 1:], rms, v, float(arc_converged[v].min()),
            float(records[v]["unit_error"].max()), limits) for v in CANDIDATES},
    }


def verdict(scenarios: dict[str, dict[str, Any]], gated: list[str], preference: list[str]) -> str:
    """Verdict from the gated scenarios only."""
    used = {k: scenarios[k] for k in gated}
    if not all(c["pass"] for s in used.values() for c in s["validity"].values()):
        return "INVALID_SETUP"
    if not any(s["defect_seen"] for s in used.values()):
        return "DEFECT_NOT_REPRODUCED"
    return core.select_candidate({k: s["candidates"] for k, s in used.items()}, preference)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("development", "confirmation"))
    parser.add_argument("--trials", type=int, default=8, help="development only")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--out", type=Path, help="output stem; default studies/phase17/results/...")
    args = parser.parse_args(argv)
    spec = load_spec()
    confirm = args.stage == "confirmation"
    if confirm and not spec["owner_approval"]:
        parser.error("owner approval is not recorded in the predeclaration; confirmation refused")
    revision = source_revision(ROOT)
    if confirm and revision["git_dirty"] is not False:
        parser.error("confirmation needs a clean committed source tree")
    design, limits = spec["design"], spec["thresholds"]
    est, seeds_spec = design["estimator"], design["seeds"]
    scenarios = {n: s for n, s in design["scenarios"].items() if confirm or not s["held_out"]}
    trials = seeds_spec["confirmation_trials"] if confirm else args.trials
    seeds = [t.seed for t in make_trial_specs(trials, seeds_spec[f"{args.stage}_base"])]
    v0_count = seeds_spec["v0_trials"] if confirm else 10 * trials
    v0_seeds = [t.seed for t in make_trial_specs(v0_count, seeds_spec[f"{args.stage}_v0_base"])]
    checked = seeds[: seeds_spec["solver_check_trials"]]
    jobs = [(n, s, est, seed, v, seed in checked) for n, s in scenarios.items() for seed in seeds
            for v in design["variants"]]
    summary, arrays = {}, {}
    with ProcessPoolExecutor(args.workers) as pool:
        outputs = list(pool.map(run_trial, jobs))
        for n, s in scenarios.items():
            loop_ok = pool.submit(base.check_loop, n, s, est, seeds[0]).result()
            first = np.array(list(pool.map(first_arc_nees, [(n, s, est, q) for q in v0_seeds], chunksize=10)))
            solver = np.array(list(pool.map(solver_difference, [(n, s, est, q) for q in checked])))
            records, restart = {}, []
            for v in design["variants"]:
                rows = [o for j, o in zip(jobs, outputs) if j[0] == n and j[4] == v]
                restart += [row.pop("restart") for row in rows if "restart" in row]
                records[v] = {key: np.stack([row[key] for row in rows]) for key in rows[0]}
                arrays.update({f"{n}/{v}/{key}": value for key, value in records[v].items()})
            restarts = np.concatenate(restart)
            arrays.update({f"{n}/v0_nees": first, f"{n}/v2a_solver": solver, f"{n}/v2b_restart": restarts})
            summary[n] = evaluate(records, first, loop_ok, solver, restarts, limits)
        kernels = pool.submit(base._kernels, *next(iter(scenarios.items()))).result()
    gated = [n for n, s in scenarios.items() if s["gated"]]
    record = {
        "id": spec["id"], "stage": args.stage,
        "verdict": (verdict(summary, gated, spec["decision"]["preference"]) if confirm
                    else "NOT_A_VERDICT (development seeds)"),
        "seeds": seeds, "v0_seed_base": seeds_spec[f"{args.stage}_v0_base"], "scenarios": summary,
        "provenance": {**revision, "python": sys.version.split()[0], "kernels": kernels,
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}},
    }
    stem = args.out or base.RESULTS / f"wp4_10r_formal_handoff_{args.stage}"
    stem.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(stem.with_suffix(".npz"), **arrays)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
