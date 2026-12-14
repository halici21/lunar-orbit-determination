"""WP4.11 driver: in which conditions does each estimator give a credible covariance?

Predeclaration: ``studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.json``.
Cells, estimators, seeds, thresholds and decision rules are read from that file.

    python studies/phase17/scripts/wp4_11_filter_stress_matrix.py development --trials 2
    python studies/phase17/scripts/wp4_11_filter_stress_matrix.py confirmation --workers 8

``development`` uses its own base seed, never gives a verdict and never opens the held-out
orbit. Every finished cell is a checkpoint; a restarted run continues after it.
Units: m, m/s, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import os

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")      # one thread per worker; also needed for bitwise repeats

import argparse
import hashlib
import json
import sys
import warnings
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from typing import Any

import numpy as np

import lunar_od as lod
from lunar_od.diagnostics import ljung_box_test
from lunar_od.dmc import DMCOptions
from lunar_od.dynamics import propagate_augmented_state
from lunar_od.ekf import run_lunar_ekf, run_lunar_iterated_smoother
from lunar_od.filters import UKFAdaptiveConfig, UnscentedTransformConfig, run_lunar_ukf
from lunar_od.measurements import measurement_sigma_vector
from lunar_od.run_provenance import source_revision
from lunar_od.srp import SRPOptions

import wp4_10_formal_handoff as base
import wp4_10_handoff_core as handoff
import wp4_10r_formal_handoff as map_driver
import wp4_10r_map_core as mapcore
import wp4_11_stress_core as core
from wp4_11_stress_evaluation import REF, evaluate

ROOT = base.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.json"
CHECKPOINTS = ROOT / "outputs/wp4_11"
PREDICTION_S = 86400.0
MAP_MAX_ITER = 40
REF_COST_TIE, REF_RESTARTS = 0.5, 3       # chi-square units, count; amendment A1 of the predeclaration
ENERGY_DRAWS = np.random.default_rng(42004).standard_normal((1000, 3))
PER_TRIAL = ("ok", "nees", "nees_cartesian", "error", "error_orbit", "covariance_orbit", "covariance_position",
             "log_score", "energy_score_m", "elapsed_s", "iterations", "prediction_nees", "prediction_error_m",
             "nis", "ljung_box_p", "nees_epoch", "warnings", "decrement",
             "start_difference")
CHECKPOINT_ONLY = ("covariance_orbit", "covariance_position", "nees_epoch")      # large; not in the committed record
_TRUTH: dict[tuple[Any, ...], np.ndarray] = {}


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def resolved_cells(spec: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Every cell as the centre with its changes applied."""
    centre = spec["design"]["centre"]
    keys = ("measurement_type", "arc_duration_h", "sample_step_s", "prior_sigma_position_m", "orbit")
    return {name: {**{k: centre[k] for k in keys}, "kind": cell["kind"], **cell["changes"]}
            for name, cell in spec["design"]["cells"].items()}


# --- the problem -----------------------------------------------------------------------------

def _setup(spec: dict[str, Any], cell: dict[str, Any]) -> dict[str, Any]:
    """WP4.10 geometry; the span covers the arc and the 24 h prediction."""
    hours = cell["arc_duration_h"]
    scenario = {"arc_duration_h": hours, "arc_stride_h": hours, "sample_step_s": cell["sample_step_s"],
                "network": "multi", "arcs": int(np.ceil(PREDICTION_S / 3600.0 / hours))}
    if cell["orbit"] != "O1":
        scenario["initial_state_mci_m_mps"] = spec["design"]["orbits"][cell["orbit"]]["initial_state_mci_m_mps"]
    return base._setup(f"{cell['orbit']}/{hours}h", scenario)


def _truth(setup: dict[str, Any], cell: dict[str, Any]) -> np.ndarray:
    """Truth history; the two dynamics cells add a force the estimators do not have."""
    j2, k_srp = cell.get("truth_j2_moon"), cell.get("truth_k_srp_m2_per_kg")
    if j2 is None and k_srp is None:
        return setup["truth"]
    key = (cell["orbit"], cell["arc_duration_h"], j2, k_srp)
    if key not in _TRUTH:
        force = {"j2_moon": j2} if j2 is not None else {"srp": SRPOptions(k_srp_m2_per_kg=k_srp)}
        _TRUTH[key] = lod.propagate_truth_with_ephemeris(
            setup["t_s"], setup["truth"][0], *setup["mu"], setup["ephemeris"], rtol=1e-12, atol=1e-12, **force)
    return _TRUTH[key]


def _clean_arc(setup: dict[str, Any], cell: dict[str, Any], truth: np.ndarray) -> Any:
    eph = setup["ephemeris"]
    return lod.build_measurement_arcs(
        cell["measurement_type"], setup["t_s"], truth, setup["starts"], setup["ends"], setup["mask"],
        setup["stations"], eph.earth_position, eph.earth_velocity, setup["et0"], noise=False,
        min_samples=base.MIN_SAMPLES)[0]


def _station_rows(cell: dict[str, Any], obs: np.ndarray) -> np.ndarray:
    return obs[:, 4 if cell["measurement_type"] == "position" else 5].astype(np.int64)


def build_problem(spec: dict[str, Any], name: str, base_seed: int, trial: int | None) -> SimpleNamespace:
    """One trial of one cell; ``trial=None`` gives noise-free data and the truth as prior mean."""
    cell = resolved_cells(spec)[name]
    setup = _setup(spec, cell)
    truth = _truth(setup, cell)
    arc = _clean_arc(setup, cell, truth)
    obs = np.array(arc.obs_data, float)
    channels = 3 if cell["measurement_type"] == "position" else 4
    sigma = measurement_sigma_vector(obs, arc.pass_geo, cell["measurement_type"]).reshape(-1, channels)
    prior_sigma = cell["prior_sigma_position_m"] * np.array([1.0] * 3 + [1e-3] * 3)
    start = truth[0, :6].copy()
    if trial is not None:
        noise, initial, stress = (np.random.default_rng(s) for s in
                                  np.random.SeedSequence([base_seed, trial]).spawn(3))
        z = noise.standard_normal(sigma.shape)
        start += prior_sigma * initial.standard_normal(6)
        if "gauss_markov_tau_s" in cell:
            z = core.gauss_markov(z, obs[:, 0], _station_rows(cell, obs), cell["gauss_markov_tau_s"])
        if "outlier_probability" in cell:
            z = core.add_outliers(z, stress, cell["outlier_probability"], cell["outlier_size_sigma"])
        obs[:, 1:1 + channels] += z * sigma
    if "gap_fraction_of_arc" in cell:
        obs = obs[core.gap_mask(obs[:, 0], tuple(cell["gap_fraction_of_arc"]))]
    eph, t = setup["ephemeris"], np.asarray(arc.t_pass_s, float)
    end = int(np.searchsorted(t, obs[:, 0].max()))
    later = int(np.searchsorted(setup["t_s"], t[end] + PREDICTION_S))
    tol = spec["design"]["tolerances"]
    return SimpleNamespace(
        cell=cell, setup=setup, t=t, obs=obs, geo=arc.pass_geo, start=start, p0=np.diag(prior_sigma**2),
        forces=(*setup["mu"], eph.earth_position, eph.sun_position), tol={"rtol": tol["rtol"], "atol": tol["atol"]},
        truth=truth[: t.size, :6], end=end, truth_end=truth[end, :6], truth_later=truth[later, :6])


def _transport(p: SimpleNamespace, x: np.ndarray, cov: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """State and covariance at t[-1] with the estimator's dynamics, from t[0]."""
    y = propagate_augmented_state(t, np.concatenate([x, np.eye(6).reshape(-1, order="F")]), *p.forces, **p.tol)[-1]
    phi = y[6:].reshape(6, 6, order="F")
    return y[:6], phi @ cov @ phi.T


# --- estimators ------------------------------------------------------------------------------

def _map_model(p: SimpleNamespace, reference: np.ndarray) -> Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]:
    """Whitened measurements and the Cartesian prior, in orbit-frame coordinates about ``reference``."""
    arc = SimpleNamespace(t_pass_s=p.t, obs_data=p.obs, pass_geo=p.geo)
    measured = map_driver.whitened_model(p.setup, p.cell, p.tol, arc, reference)
    root = np.diag(1.0 / np.sqrt(np.diag(p.p0)))

    def model(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        residual, design = measured(xi)
        x = mapcore.orbit_frame_state(xi, reference)
        jacobian = mapcore.orbit_frame_state_jacobian(xi, reference)
        return np.concatenate([residual, root @ (p.start - x)]), np.vstack([design, root @ jacobian])

    return model


def _run_ref(p: SimpleNamespace, spec: dict[str, Any], _: dict[str, Any]) -> dict[str, Any]:
    """MAP reference from two starts. It knows the truth, so it is not a candidate.

    The lower cost is kept; costs closer than ``REF_COST_TIE`` are one solution and the one with
    the smaller last step is kept (amendment A1: round-off moves the cost of a 24 h arc by ~0.04).
    A kept solution that has not converged is restarted after one undamped Gauss-Newton step,
    because the same round-off can reject every damped step.
    """
    model, limit = _map_model(p, p.start), spec["thresholds"]["v1_sigma_max"]
    fits = [mapcore.map_fit(model, np.zeros((6, 6)), max_iter=MAP_MAX_ITER, tol_sigma=limit, start=start)
            for start in (np.zeros(6), handoff.orbit_frame_coordinates(p.truth[0], p.start))]
    lowest = min(f.cost for f in fits)
    fit = min((f for f in fits if f.cost <= lowest + REF_COST_TIE), key=lambda f: f.decrement)
    apart = float(np.max(np.abs(fits[0].xi - fits[1].xi) / np.sqrt(np.diag(fit.covariance))))
    for _restart in range(REF_RESTARTS):
        if fit.converged:
            break
        residual, design = model(fit.xi)
        fit = mapcore.map_fit(model, np.zeros((6, 6)), max_iter=MAP_MAX_ITER, tol_sigma=limit,
                              start=fit.xi + fit.covariance @ (design.T @ residual))
    x = mapcore.orbit_frame_state(fit.xi, p.start)
    jacobian = mapcore.orbit_frame_state_jacobian(fit.xi, p.start)
    x, cov = _transport(p, x, jacobian @ fit.covariance @ jacobian.T, p.t[: p.end + 1])
    return {"x": x, "p": cov, "ok": fit.converged, "iterations": fit.iterations, "decrement": fit.decrement,
            "start_difference": apart}


def _run_bls(p: SimpleNamespace, _: dict[str, Any], options: dict[str, Any]) -> dict[str, Any]:
    fit = getattr(lod, f"estimate_{p.cell['measurement_type']}_bls_lm")
    x, status, stats = fit(
        p.t, p.obs, p.start, p.geo, *p.forces, prior_sqrt_information=handoff.equilibrated_sqrt_information(p.p0),
        return_posterior=True, max_iter=options["max_iter"], damping_schedule=options["damping_schedule"], **p.tol)
    x, cov = _transport(p, x[:6], np.asarray(stats.posterior_covariance), p.t[: p.end + 1])
    return {"x": x, "p": cov, "ok": status in ("Converged", "J-Stab")}


def _run_ieks(p: SimpleNamespace, _: dict[str, Any], __: dict[str, Any]) -> dict[str, Any]:
    out = run_lunar_iterated_smoother(p.t, p.obs, p.start, p.p0, p.geo, *p.forces, **p.tol)
    smoothed = out.result.smoothed
    return {"x": smoothed.state_estimates[-1], "p": smoothed.covariances[-1], "ok": out.status == "Converged",
            "iterations": out.iterations}


def _run_ekf(p: SimpleNamespace, _: dict[str, Any], __: dict[str, Any]) -> dict[str, Any]:
    out = run_lunar_ekf(p.t, p.obs, p.start, p.p0, p.geo, *p.forces, **p.tol)
    return {"x": out.final_state, "p": out.final_covariance, "ok": True, "filter": out}


def _run_srukf(p: SimpleNamespace, _: dict[str, Any], options: dict[str, Any], **extra: Any) -> dict[str, Any]:
    start, p0 = p.start, p.p0
    if "dmc_sigma_mps2" in options:
        extra["dmc"] = DMCOptions(options["dmc_sigma_mps2"], options["dmc_tau_s"])
        start = np.concatenate([start, np.zeros(3)])
        p0 = np.diag(np.concatenate([np.diag(p0), np.full(3, options["dmc_initial_sigma_mps2"] ** 2)]))
    if "robust_loss" in options:
        extra["adaptive_config"] = UKFAdaptiveConfig(
            robust_measurement_update=True, robust_loss=options["robust_loss"],
            robust_student_t_dof=options["robust_student_t_dof"])
    out = run_lunar_ukf(p.t, p.obs, start, p0, p.geo, *p.forces,
                        config=UnscentedTransformConfig(alpha=options["alpha"]), **p.tol, **extra)
    return {"x": out.final_state[:6], "p": out.final_covariance[:6, :6], "ok": True, "filter": out}


RUNNERS = {REF: _run_ref, "BLS_LM": _run_bls, "BLS_LM_NIELSEN": _run_bls, "IEKS": _run_ieks, "EKF": _run_ekf,
           "SRUKF": _run_srukf, "SRUKF_ROBUST": _run_srukf, "SRUKF_DMC": _run_srukf}


# --- one trial -------------------------------------------------------------------------------

def _filter_history(p: SimpleNamespace, out: Any) -> dict[str, Any]:
    """NIS per component, whiteness of the range-rate innovation and NEES at every update."""
    rows = np.asarray(out.obs_indices, int)
    sigma = np.sqrt(np.diagonal(out.innovation_covariances, axis1=1, axis2=2))
    scaled = np.asarray(out.innovations) / sigma
    history = {"nis": np.mean(scaled**2, axis=0)}
    if p.cell["measurement_type"] == "range_rate":
        run = core.longest_pass(p.obs[rows, 0], _station_rows(p.cell, p.obs)[rows], p.cell["sample_step_s"])
        history["ljung_box_p"] = ljung_box_test(scaled[run, 1]).p_value
    index = np.searchsorted(p.t, p.obs[rows, 0])
    history["nees_epoch"] = np.array([
        handoff.orbit_frame_nees(x[:6], p.truth[i], c[:6, :6])
        for x, c, i in zip(out.state_estimates, out.covariances, index)])
    return history


def _score(p: SimpleNamespace, out: dict[str, Any]) -> dict[str, Any]:
    """Every per-trial number of one finished estimate at the last observation epoch."""
    x, cov = np.asarray(out["x"], float), np.asarray(out["p"], float)
    g = handoff.orbit_frame_jacobian(x, x)
    covariance_orbit = g @ cov @ g.T
    error_orbit = handoff.orbit_frame_coordinates(p.truth_end, x)
    nees = handoff.nees(error_orbit, covariance_orbit)
    later, later_cov = _transport(p, x, cov, np.array([p.t[p.end], p.t[p.end] + PREDICTION_S]))
    row = {"nees": nees, "nees_cartesian": handoff.nees(x - p.truth_end, cov), "error": x - p.truth_end,
           "error_orbit": error_orbit, "covariance_orbit": covariance_orbit, "covariance_position": cov[:3, :3],
           "log_score": core.log_score(nees, covariance_orbit),
           "energy_score_m": core.energy_score((p.truth_end - x)[:3], cov[:3, :3], ENERGY_DRAWS),
           "prediction_nees": handoff.orbit_frame_nees(later, p.truth_later, later_cov),
           "prediction_error_m": float(np.linalg.norm((later - p.truth_later)[:3]))}
    if "filter" in out:
        row.update(_filter_history(p, out["filter"]))
    return row


def run_trial(job: tuple[str, int, int]) -> dict[str, dict[str, Any]]:
    """All estimators of one cell on one seeded trial. A failure is a row with ok = False."""
    name, base_seed, trial = job
    spec = load_spec()
    problem = build_problem(spec, name, base_seed, trial)
    estimators = {REF: {}, **{k: v for k, v in spec["design"]["estimators"].items() if name in v["cells"]}}
    rows: dict[str, dict[str, Any]] = {}
    for label, options in estimators.items():
        row: dict[str, Any] = {"ok": False, "failure": ""}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            clock = perf_counter()
            try:
                out = RUNNERS[label](problem, spec, options)
                row["elapsed_s"] = perf_counter() - clock
                row.update({k: out[k] for k in ("iterations", "decrement", "start_difference") if k in out})
                if not np.all(np.isfinite(out["x"])):
                    row["failure"] = "non-finite state"
                elif not core.is_covariance(np.asarray(out["p"], float)):
                    row["failure"] = "covariance not positive definite"
                else:
                    row.update(_score(problem, out), ok=bool(out["ok"]), failure="" if out["ok"] else "not converged")
            except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as error:
                row.setdefault("elapsed_s", perf_counter() - clock)      # counted and reported as a failed run
                row["failure"] = f"{type(error).__name__}: {error}"[:200]
                row["ok"] = False
            row["warnings"] = len(caught)
        rows[label] = row
    return rows


# --- validity controls of one cell -----------------------------------------------------------

def linear_theory(name: str) -> dict[str, float]:
    """Noise-free residual at the truth, REF position sigma at the truth and the C9 answer."""
    spec = load_spec()
    p = build_problem(spec, name, 0, None)
    residual, design = _map_model(p, p.start)(np.zeros(6))
    n = residual.size - 6
    jacobian = mapcore.orbit_frame_state_jacobian(np.zeros(6), p.start)
    size = np.linalg.norm(design, axis=0)
    inverse = np.linalg.inv(np.linalg.qr(design / size, mode="r")) / size[:, None]
    _, cov = _transport(p, p.truth[0], jacobian @ inverse @ inverse.T @ jacobian.T, p.t[: p.end + 1])
    out = {"residual_at_truth_sigma": float(np.max(np.abs(residual[:n]))),
           "bound_position_rms_m": float(np.sqrt(np.trace(cov[:3, :3])))}
    tau = p.cell.get("gauss_markov_tau_s")
    if tau is not None:
        channels = n // len(p.obs)
        t, station = p.obs[:, 0], _station_rows(p.cell, p.obs)
        same = station[:, None] == station[None]
        correlation = np.kron(np.where(same, np.exp(-np.abs(t[:, None] - t[None]) / tau), 0.0), np.eye(channels))
        out["expected_nees"] = core.expected_nees(design[:n], design[n:].T @ design[n:], correlation)
    return out


def matched_j2_nees(job: tuple[str, int, int]) -> float:
    """V3: NEES/6 of the SR-UKF on the C11 truth when it is given the omitted J2."""
    name, base_seed, trial = job
    spec = load_spec()
    p = build_problem(spec, name, base_seed, trial)
    out = _run_srukf(p, spec, spec["design"]["estimators"]["SRUKF"], j2_moon=p.cell["truth_j2_moon"])
    return handoff.orbit_frame_nees(out["x"], p.truth_end, out["p"]) / core.DOF


def _repeatable(first: dict[str, dict[str, Any]], second: dict[str, dict[str, Any]]) -> bool:
    return all(np.array_equal(np.asarray(first[e][k]), np.asarray(second[e][k]), equal_nan=True)
               for e in first for k in ("nees", "error") if k in first[e] or k in second[e])


# --- one cell --------------------------------------------------------------------------------

def _stack(rows: list[dict[str, dict[str, Any]]], label: str) -> dict[str, np.ndarray]:
    """Arrays over trials; a missing value of a failed run is NaN."""
    records = [r[label] for r in rows]
    out = {"failure": np.array([r["failure"] for r in records], dtype="U200")}
    for key in PER_TRIAL:
        sample = next((np.asarray(r[key]) for r in records if key in r), None)
        if sample is not None:
            blank = np.full(sample.shape, np.nan)
            out[key] = np.array([r.get(key, blank) for r in records])
    return out


def run_cell(pool: ProcessPoolExecutor, spec: dict[str, Any], name: str, base_seed: int, trials: int) -> dict[str, Any]:
    """Arrays of one cell: ``estimator/key`` over trials plus ``control/key``."""
    jobs = [(name, base_seed, i) for i in range(trials)]
    rows = list(pool.map(run_trial, jobs))
    arrays = {f"{label}/{k}": v for label in rows[0] for k, v in _stack(rows, label).items()}
    arrays.update({f"control/{k}": np.array(v) for k, v in pool.submit(linear_theory, name).result().items()})
    limits = spec["thresholds"]
    if name == "C11":
        arrays["control/v3_r"] = np.array(list(pool.map(matched_j2_nees, jobs[: limits["v3_trials"]])))
    if name == "C0":
        again = list(pool.map(run_trial, jobs[: limits["v5_trials"]]))
        arrays["control/v5_repeat"] = np.array([_repeatable(a, b) for a, b in zip(rows, again)])
    return arrays


# --- command line ----------------------------------------------------------------------------

def _lower_priority() -> None:
    """Yield the CPU to the owner's other work (Windows only; other systems keep their priority)."""
    if sys.platform == "win32":
        import ctypes

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = ctypes.c_void_p                       # a 64-bit pseudo handle, not an int
        kernel.SetPriorityClass.argtypes = (ctypes.c_void_p, ctypes.c_ulong)
        if not kernel.SetPriorityClass(kernel.GetCurrentProcess(), 0x00004000):  # BELOW_NORMAL_PRIORITY_CLASS
            raise ctypes.WinError(ctypes.get_last_error())


def _source_identity() -> str:
    """Hash of everything that decides a number: the predeclaration, the study scripts and the library."""
    files = [PREDECLARATION, *sorted(Path(__file__).parent.glob("wp4_1*.py")), *sorted((ROOT / "src/lunar_od").glob("*.py"))]
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.name.encode() + path.read_bytes().replace(b"\r\n", b"\n"))
    return digest.hexdigest()


def _kernels(name: str) -> list[dict[str, Any]]:
    spec = load_spec()
    return _setup(spec, resolved_cells(spec)[name])["kernels"]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("development", "confirmation"))
    parser.add_argument("--trials", type=int, default=2, help="development only")
    parser.add_argument("--cells", nargs="+", help="development only; default every cell on orbit O1")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    spec = load_spec()
    design, seeds = spec["design"], spec["design"]["seeds"]
    confirm = args.stage == "confirmation"
    revision = source_revision(ROOT)
    if confirm and not spec["owner_approval"]:
        parser.error("owner approval is not recorded in the predeclaration; confirmation refused")
    if confirm and (revision["git_dirty"] is not False or args.cells):
        parser.error("confirmation runs every cell from a clean committed source tree")
    everything = resolved_cells(spec)
    names = list(everything) if confirm else (args.cells or [n for n, c in everything.items() if c["orbit"] == "O1"])
    if not confirm and any(everything[n]["orbit"] != "O1" for n in names):
        parser.error("the held-out orbit is not opened in development")
    trials = design["trials_per_cell"] if confirm else args.trials
    identity = _source_identity()
    folder = CHECKPOINTS / f"{args.stage}_{trials}_{identity[:12]}"
    folder.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict[str, np.ndarray]] = {}
    with ProcessPoolExecutor(args.workers, initializer=_lower_priority) as pool:
        kernels = pool.submit(_kernels, names[0]).result()
        for name in names:
            checkpoint, clock = folder / f"{name}.npz", perf_counter()
            if not checkpoint.exists():
                arrays = run_cell(pool, spec, name, seeds[f"{args.stage}_base"], trials)
                partial = checkpoint.with_suffix(".partial.npz")
                np.savez_compressed(partial, **arrays)
                partial.replace(checkpoint)                                      # a killed run leaves no half cell
            with np.load(checkpoint) as stored:
                results[name] = dict(stored)
            summary = evaluate(spec, {name: results[name]})["cells"][name]
            print(name, f"{perf_counter() - clock:.0f} s", "valid" if summary["valid"] else "INVALID", {
                e: (v["label"], round(v.get("r_mean", float("nan")), 2), v["failed"])
                for e, v in summary["estimators"].items()}, flush=True)
    summary = evaluate(spec, results)
    record = {
        "id": spec["id"], "stage": args.stage, "trials_per_cell": trials,
        "seed_base": seeds[f"{args.stage}_base"], "source_identity_sha256": identity,
        **summary, **({} if confirm else {"verdict": "NOT_A_VERDICT (development seeds)"}),
        "provenance": {**revision, "python": sys.version.split()[0], "kernels": kernels, "workers": args.workers,
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}},
    }
    stem = (base.RESULTS if confirm else folder) / f"wp4_11_filter_stress_matrix_{args.stage}"
    per_trial = {f"{n}/{k}": v if k.endswith("/nees") or v.dtype.kind != "f" else v.astype(np.float32)
                 for n, a in results.items() for k, v in a.items() if not k.endswith(CHECKPOINT_ONLY)}
    per_trial.update({f"{n}/{k}_mean": np.nanmean(v, axis=0) for n, a in results.items() for k, v in a.items()
                      if k.endswith("nees_epoch")})
    np.savez_compressed(stem.with_suffix(".npz"), **per_trial)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], stem.with_suffix(".json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
