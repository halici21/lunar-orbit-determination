"""WP4.10 driver: which covariance handoff between arcs is consistent?

Predeclaration: ``studies/phase17/configs/wp4_10_formal_handoff_predeclaration.json``.
Scenarios, variants, seeds, thresholds and the decision rule are read from that file.

    python studies/phase17/scripts/wp4_10_formal_handoff.py development --trials 2
    python studies/phase17/scripts/wp4_10_formal_handoff.py confirmation

``development`` uses its own base seed and never gives a verdict. ``confirmation``
refuses to run until the owner approval is recorded in the predeclaration.
Units: m, m/s, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np

import lunar_od as lod
from lunar_od import scenarios as sc
from lunar_od.ephemeris_generation import gravitational_parameters
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.q_tuning import Q_TUNING_DEFAULT_CASES
from lunar_od.run_provenance import furnished_kernels, source_revision
from lunar_od.thesis_matrix import (
    THESIS_COLD_START_SIGMA_POS_M,
    THESIS_COLD_START_SIGMA_VEL_MPS,
    THESIS_EPHEMERIS_STEP_S,
    THESIS_MIN_ELEVATION_DEG,
    thesis_network_by_name,
)

import wp4_10_handoff_core as core

ROOT = Path(__file__).resolve().parents[3]
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_10_formal_handoff_predeclaration.json"
RESULTS = ROOT / "studies/phase17/results"
GAP_THRESHOLD_S = 300.0        # desktop preset default (ScenarioModel.gap_threshold_s)
MIN_SAMPLES = 6                # desktop preset default (ScenarioModel.min_visibility_samples)
EPHEMERIS_MARGIN_S = 7200.0    # the integrator samples past the last epoch
OUTER_MAX = 20                 # relinearisations of the orbit-frame prior per arc
OUTER_TOL_SIGMA = 0.01         # stop when the estimate moves less than 1 % of sigma
CANDIDATES = ("B_EQ_Q0", "C1_EQ_QSMALL", "C2_EQ_QMEDIUM", "C3_EQ_ORBIT_FRAME", "C4_ORBIT_FRAME_QSMALL")
ORBIT_FRAME = ("C3_EQ_ORBIT_FRAME", "C4_ORBIT_FRAME_QSMALL")
Q_BY_VARIANT = {"C1_EQ_QSMALL": "Qsmall", "C2_EQ_QMEDIUM": "Qmedium", "C4_ORBIT_FRAME_QSMALL": "Qsmall"}
PARITY_VARIANTS = ("A_FLOOR_Q0", "C3_EQ_ORBIT_FRAME")
_CACHE: dict[str, dict[str, Any]] = {}


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def _setup(name: str, scenario: dict[str, Any]) -> dict[str, Any]:
    """Truth, stations and arc windows of one scenario; built once per worker process."""
    if name in _CACHE:
        return _CACHE[name]
    import spiceypy as spice

    from desktop_app.services.scenario_execution import planned_segments

    fixture = json.loads((ROOT / "fixtures/spice_snapshots.json").read_text(encoding="utf-8"))
    initial, mu = fixture["initial_state"], gravitational_parameters()
    step = float(scenario["sample_step_s"])
    # one spare stride: an arc without enough visible samples is dropped by the arc builder
    span = (scenario["arcs"] + 3) * scenario["arc_stride_h"] * 3600.0
    t_s = np.arange(0.0, span + step, step)
    lod.load_spice_kernels()
    et0 = float(spice.str2et(fixture["epoch_utc"]))
    ephemeris = lod.sample_moon_centered_ephemeris(
        et0, np.arange(0.0, span + EPHEMERIS_MARGIN_S, THESIS_EPHEMERIS_STEP_S))
    state0 = scenario.get("initial_state_mci_m_mps", initial["state_mci_j2000_m_mps"])   # WP4.10-R S3
    truth = lod.propagate_truth_with_ephemeris(
        t_s, np.asarray(state0, float), *mu, ephemeris, rtol=1e-12, atol=1e-12)
    by_name = {station.name: station for station in lod.range_rate_stations()}
    stations = [by_name[n] for n in thesis_network_by_name(scenario["network"]).station_names]
    visibility = lod.VisibilityConfig(
        r_moon_mean_m=float(initial["r_moon_mean_m"]), earth_rotation_rad_s=7.292115e-5,
        epoch_utc=fixture["epoch_utc"], min_elevation_deg=THESIS_MIN_ELEVATION_DEG)
    _, _, mask, _ = lod.analyze_visibility_gap_with_transforms(
        t_s, truth, stations, ephemeris.earth_position, lod.sample_j2000_to_itrf93_transforms(et0, t_s),
        GAP_THRESHOLD_S, visibility)
    starts, ends = planned_segments(t_s, scenario["arc_duration_h"], scenario["arc_stride_h"])
    _CACHE[name] = dict(mu=mu, ephemeris=ephemeris, truth=truth, t_s=t_s, stations=stations, et0=et0,
                        mask=mask, starts=starts, ends=ends, kernels=furnished_kernels())
    return _CACHE[name]


def _arcs(setup: dict[str, Any], scenario: dict[str, Any], seed: int) -> tuple[Any, ...]:
    eph = setup["ephemeris"]
    arcs = lod.build_measurement_arcs(
        scenario["measurement_type"], setup["t_s"], setup["truth"], setup["starts"], setup["ends"],
        setup["mask"], setup["stations"], eph.earth_position, eph.earth_velocity, setup["et0"],
        noise=True, rng=np.random.default_rng(seed), min_samples=MIN_SAMPLES)
    if len(arcs) < scenario["arcs"]:
        raise RuntimeError(f"only {len(arcs)} arcs; the predeclaration needs {scenario['arcs']}")
    return arcs[: scenario["arcs"]]


def _cold_start(seed: int) -> np.ndarray:
    rng = np.random.default_rng(np.random.SeedSequence([seed, 1]))
    return np.concatenate([THESIS_COLD_START_SIGMA_POS_M * rng.standard_normal(3),
                           THESIS_COLD_START_SIGMA_VEL_MPS * rng.standard_normal(3)])


def _estimate(setup: dict[str, Any], scenario: dict[str, Any], est: dict[str, Any], arc: Any,
              x0: np.ndarray, prior: dict[str, np.ndarray], estimator: str):
    eph = setup["ephemeris"]
    kind = "position" if scenario["measurement_type"] == "position" else "range_rate"
    fit = getattr(lod, f"estimate_{kind}_{estimator}")
    return fit(arc.t_pass_s, arc.obs_data, x0, arc.pass_geo, *setup["mu"], eph.earth_position,
               eph.sun_position, max_iter=est["max_iter"], rtol=est["rtol"], atol=est["atol"],
               return_posterior=True, **prior)


def _fit(variant: str, setup: dict[str, Any], scenario: dict[str, Any], est: dict[str, Any], arc: Any,
         x0: np.ndarray, prior: dict[str, np.ndarray], estimator: str) -> tuple[np.ndarray, bool, Any, int]:
    """Fit one arc; the orbit-frame prior is relinearised at the estimate until it stops moving."""
    x, reason, stats = _estimate(setup, scenario, est, arc, x0, prior, estimator)
    good, outer = reason in ("Converged", "J-Stab"), 1
    if variant not in ORBIT_FRAME or not prior:
        return x[:6], good, stats, outer
    for outer in range(2, OUTER_MAX + 1):
        mean, r = core.relinearised_prior(x[:6], x0, prior["prior_sqrt_information"])
        previous = x[:6]
        x, reason, stats = _estimate(setup, scenario, est, arc, mean, {"prior_sqrt_information": r}, estimator)
        sigma = np.sqrt(np.diag(stats.posterior_covariance))
        if np.max(np.abs(x[:6] - previous) / sigma) <= OUTER_TOL_SIGMA:
            return x[:6], reason in ("Converged", "J-Stab"), stats, outer
    return x[:6], False, stats, outer


def _handoff(variant: str, setup: dict[str, Any], est: dict[str, Any], x: np.ndarray,
             stats: Any, t0: float, t1: float) -> tuple[np.ndarray, dict[str, np.ndarray], np.ndarray]:
    """Propagated start, estimator prior arguments and the handed-over covariance."""
    eph = setup["ephemeris"]
    x1, p1 = sc._propagate_formal_handoff(
        x, stats.posterior_covariance, t0, t1, *setup["mu"], eph.earth_position, eph.sun_position, None,
        rtol=est["rtol"], atol=est["atol"])
    if variant == "H_HOT":
        return x1, {}, p1
    if variant == "A_FLOOR_Q0":
        return x1, {"prior_covariance": p1}, p1
    if variant in Q_BY_VARIANT:
        p1 = p1 + next(c.covariance for c in Q_TUNING_DEFAULT_CASES if c.label == Q_BY_VARIANT[variant])
    return x1, {"prior_sqrt_information": core.equilibrated_sqrt_information(p1)}, p1


def _sqrt_formal_difference(setup: dict[str, Any], est: dict[str, Any], x: np.ndarray, stats: Any,
                            t0: float, t1: float, r_study: np.ndarray) -> float:
    """V2: prior information of variant B against production sqrt_formal, same posterior."""
    eph = setup["ephemeris"]
    _, r, _ = sc._propagate_sqrt_information_handoff(
        x, stats.posterior_sqrt_information, t0, t1, *setup["mu"], eph.earth_position, eph.sun_position, None,
        rtol=est["rtol"], atol=est["atol"])
    return core.prior_cost_difference(r, r_study)


def _unit_error(covariance: np.ndarray, inverse: Callable[[np.ndarray], np.ndarray] | None = None) -> float:
    """Largest normalised change of the prior information when P is given in km and mm/s.

    A common factor on both blocks would not test a floor that is relative to lam_max.
    """
    def equilibrated(p: np.ndarray) -> np.ndarray:
        r = core.equilibrated_sqrt_information(p)
        return r.T @ r

    invert = inverse or equilibrated
    units = np.array([1e-3] * 3 + [1e3] * 3)
    both = np.outer(units, units)
    a, b = invert(covariance), invert(covariance * both) * both
    d = np.sqrt(np.diag(a))
    return float(np.max(np.abs(a - b) / d[:, None] / d[None, :]))


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, str, str]) -> dict[str, np.ndarray]:
    """One trial, one variant: the chain of arc fits."""
    name, scenario, est, seed, variant, estimator = job
    setup = _setup(name, scenario)
    arcs = _arcs(setup, scenario, seed)
    out: dict[str, list[Any]] = {k: [] for k in (
        "error", "sigma", "nees", "nees_cartesian", "converged", "outer", "floor_ratio", "unit_error", "sqrt_diff")}
    x0, prior = arcs[0].truth_state_history_mci[0, :6] + _cold_start(seed), {}
    for k, arc in enumerate(arcs):
        x, good, stats, outer = _fit(variant, setup, scenario, est, arc, x0, prior, estimator)
        truth, p = arc.truth_state_history_mci[0, :6], np.asarray(stats.posterior_covariance)
        out["error"].append(x - truth)
        out["sigma"].append(np.sqrt(np.diag(p)))
        out["nees"].append(core.orbit_frame_nees(x, truth, p) / 6.0)
        out["nees_cartesian"].append(core.nees(x - truth, p) / 6.0)
        out["converged"].append(good)
        out["outer"].append(outer)
        if k + 1 == len(arcs):
            break
        t0, t1 = float(arc.t_pass_s[0]), float(arcs[k + 1].t_pass_s[0])
        x0, prior, p1 = _handoff(variant, setup, est, x, stats, t0, t1)
        out["floor_ratio"].append(core.floor_ratio(p1))
        out["unit_error"].append(0.0 if variant in ("A_FLOOR_Q0", "H_HOT") else _unit_error(p1))
        if variant == "B_EQ_Q0" and estimator == "srif" and k == 0:
            out["sqrt_diff"].append(_sqrt_formal_difference(
                setup, est, x, stats, t0, t1, prior["prior_sqrt_information"]))
    return {key: np.asarray(value) for key, value in out.items()}


def check_loop(name: str, scenario: dict[str, Any], est: dict[str, Any], seed: int) -> bool:
    """V1: the study loop for A equals run_batch_arc_sequence(start_mode='formal') bitwise."""
    setup = _setup(name, scenario)
    arcs, eph = _arcs(setup, scenario, seed), setup["ephemeris"]
    bank = [_cold_start(seed)] + [np.zeros(6)] * (len(arcs) - 1)
    reference = lod.run_batch_arc_sequence(
        arcs, scenario["measurement_type"], "formal", "srif", *setup["mu"], eph.earth_position, eph.sun_position,
        cold_start_bank=bank, max_iter=est["max_iter"], rtol=est["rtol"], atol=est["atol"])
    expected = np.array([r.estimated_state - a.truth_state_history_mci[0, :6]
                         for r, a in zip(reference.arc_results, arcs)])
    return bool(np.array_equal(expected, run_trial((name, scenario, est, seed, "A_FLOOR_Q0", "srif"))["error"]))


def _rms_position(record: dict[str, np.ndarray]) -> np.ndarray:
    return np.sqrt(np.mean(np.sum(record["error"][:, 1:, :3] ** 2, axis=2), axis=1))


def bls_difference(srif: dict[str, np.ndarray], bls: list[dict[str, np.ndarray]]) -> dict[str, Any]:
    """Diagnostic only: BLS-LM against SRIF on the same trials, in SRIF sigmas."""
    n = len(bls)
    dx = np.abs(np.stack([r["error"] for r in bls]) - srif["error"][:n]) / srif["sigma"][:n]
    return {"trials": n, "dx_over_sigma_median": float(np.median(dx)), "dx_over_sigma_max": float(dx.max()),
            "bls_converged_fraction": float(np.mean([r["converged"] for r in bls]))}


def evaluate(records: dict[str, dict[str, np.ndarray]], loop_ok: bool, limits: dict[str, Any]) -> dict[str, Any]:
    """Validity controls and gates of one scenario; records are stacked over trials."""
    trials = records["A_FLOOR_Q0"]["nees"].shape[0]
    low, high = core.anees_interval(trials, 6, limits["v0_probability"])
    arc1 = float(records["A_FLOOR_Q0"]["nees"][:, 0].mean())
    sqrt_diff = float(records["B_EQ_Q0"]["sqrt_diff"].max())
    rms = {variant: _rms_position(record) for variant, record in records.items()}
    per_arc = {v: r["nees"][:, 1:].mean(axis=0) for v, r in records.items()}
    cap = limits["anees_over_6_per_arc_max"]
    return {
        "trials": trials,
        "validity": {
            "V0_arc1": {"anees_over_6": arc1, "interval": [low, high], "pass": bool(low <= arc1 <= high)},
            "V1_loop": {"pass": loop_ok},
            "V2_sqrt": {"prior_cost_difference": sqrt_diff, "pass": bool(sqrt_diff <= limits["v2_prior_cost_max"])},
        },
        "defect_seen": bool(max(per_arc["A_FLOOR_Q0"].max(), per_arc["B_EQ_Q0"].max()) > cap),
        "variants": {v: {"anees_over_6_per_arc": per_arc[v].tolist(),
                         "cartesian_anees_over_6_median": float(np.median(r["nees_cartesian"][:, 1:])),
                         "rms_position_m_median": float(np.median(rms[v])),
                         "converged_fraction": float(r["converged"].mean()),
                         "outer_iterations_max": int(r["outer"].max()),
                         "floor_active_fraction": float(np.mean(r["floor_ratio"] < 1.0))}
                     for v, r in records.items()},
        "strict_chi2_interval": list(core.anees_interval(trials, 6, 0.99)),
        "candidates": {v: core.evaluate_candidate(
            records[v]["nees"][:, 1:], rms, v, float(records[v]["converged"].mean()),
            float(records[v]["unit_error"].max()), limits) for v in CANDIDATES},
    }


def verdict(scenarios: dict[str, dict[str, Any]], preference: list[str]) -> str:
    if not all(c["pass"] for s in scenarios.values() for c in s["validity"].values()):
        return "INVALID_SETUP"
    if not any(s["defect_seen"] for s in scenarios.values()):
        return "DEFECT_NOT_REPRODUCED"
    return core.select_candidate({k: s["candidates"] for k, s in scenarios.items()}, preference)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("development", "confirmation"))
    parser.add_argument("--trials", type=int, default=2, help="development only")
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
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
    trials = design["seeds"]["confirmation_trials"] if confirm else args.trials
    seeds = [t.seed for t in make_trial_specs(trials, design["seeds"][f"{args.stage}_base"])]
    est = design["estimator"]
    jobs = [(n, s, est, seed, v, "srif") for n, s in design["scenarios"].items() for seed in seeds
            for v in design["variants"]]
    parity = [(n, s, est, seed, v, "bls_lm") for n, s in design["scenarios"].items()
              for seed in seeds[: design["estimator"]["bls_lm_diagnostic_trials"]] for v in PARITY_VARIANTS]
    summary, arrays = {}, {}
    with ProcessPoolExecutor(args.workers) as pool:
        loops = {n: pool.submit(check_loop, n, s, est, seeds[0]) for n, s in design["scenarios"].items()}
        outputs = list(pool.map(run_trial, jobs))
        bls = list(pool.map(run_trial, parity))
        for n in design["scenarios"]:
            records = {}
            for v in design["variants"]:
                rows = [o for j, o in zip(jobs, outputs) if j[0] == n and j[4] == v]
                records[v] = {key: np.stack([r[key] for r in rows]) for key in rows[0]}
                arrays.update({f"{n}/{v}/{key}": value for key, value in records[v].items()})
            summary[n] = evaluate(records, loops[n].result(), limits)
            summary[n]["bls_lm_diagnostic"] = {v: bls_difference(
                records[v], [o for j, o in zip(parity, bls) if j[0] == n and j[4] == v]) for v in PARITY_VARIANTS}
        kernels = pool.submit(_kernels, *next(iter(design["scenarios"].items()))).result()
    record = {
        "id": spec["id"], "stage": args.stage,
        "verdict": verdict(summary, spec["decision"]["preference"]) if confirm else "NOT_A_VERDICT (development seeds)",
        "seeds": seeds, "scenarios": summary,
        "provenance": {**revision, "python": sys.version.split()[0], "kernels": kernels,
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}},
    }
    stem = args.out or RESULTS / f"wp4_10_formal_handoff_{args.stage}"
    stem.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(stem.with_suffix(".npz"), **arrays)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], stem.with_suffix(".json"))
    return 0


def _kernels(name: str, scenario: dict[str, Any]) -> list[dict[str, Any]]:
    return _setup(name, scenario)["kernels"]


if __name__ == "__main__":
    raise SystemExit(main())
