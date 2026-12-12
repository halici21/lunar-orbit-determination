"""WP4.12 driver: does an IEKS solution of the first data give a filter a credible start?

Predeclaration: ``studies/phase17/configs/wp4_12_ieks_start_predeclaration.json``.
Cells, estimators, seeds, thresholds and the handover rule are read from that file. The problem,
the MAP reference and the scores are those of the WP4.11 driver.

    python studies/phase17/scripts/wp4_12_ieks_start.py development --trials 2
    python studies/phase17/scripts/wp4_12_ieks_start.py confirmation --workers 8

``development`` uses its own base seed, never gives a verdict and never opens the held-out
orbit. Every finished cell is a checkpoint; a restarted run continues after it.
Units: m, m/s, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import warnings
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from importlib import metadata
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from typing import Any

import wp4_11_filter_stress_matrix as wp11          # first: it limits the BLAS threads before numpy loads

import numpy as np

from lunar_od.ekf import run_lunar_iterated_smoother
from lunar_od.run_provenance import source_revision

import wp4_10_handoff_core as handoff
import wp4_10r_formal_handoff as map_driver
import wp4_10r_map_core as mapcore
import wp4_11_stress_core as stress
import wp4_12_handover_core as core
from wp4_12_start_evaluation import HANDOVER, REF, evaluate

ROOT = wp11.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_12_ieks_start_predeclaration.json"
CHECKPOINTS = ROOT / "outputs/wp4_12"
SHORT_WINDOW_S = 3600.0                 # SHORT_SRUKF; predeclared in words
NU_HORIZON = 150                        # observations after the handover; predeclared in words
WINDOW_KEYS = ("window_time_min", "window_converged", "window_cost", "window_cost_limit", "window_covariance_ok",
               "window_nu")
MAX_WINDOWS = 24                        # 12 h in steps of 30 min
GEOMETRY_HISTORIES = ("t_s", "earth_pos_mci_m", "earth_vel_mci_mps", "x_j2000_to_itrf93")      # one row per epoch
CONTROL_CELLS = ("W0", "W2")            # V2; V5 uses W0


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


# --- the handover ----------------------------------------------------------------------------

def _window_fit(p: SimpleNamespace, count: int) -> dict[str, Any]:
    """Production IEKS on the first ``count`` observations: state and covariance at their last epoch."""
    k = int(np.searchsorted(p.t, p.obs[count - 1, 0]))
    out = run_lunar_iterated_smoother(p.t[: k + 1], p.obs[:count], p.start, p.p0, p.geo, *p.forces, **p.tol)
    smoothed = out.result.smoothed
    cov = np.asarray(smoothed.covariances[-1])
    return {"k": k, "x": np.asarray(smoothed.state_estimates[-1]), "p": 0.5 * (cov + cov.T),
            "converged": out.status == "Converged", "cost": float(out.history[-1]["cost"])}


def remaining_problem(p: SimpleNamespace, k: int, x: np.ndarray, cov: np.ndarray) -> SimpleNamespace:
    """The same trial from epoch ``k`` on: later observations only, the given state as prior.

    The time index of an observation selects both the state history and the station geometry, so
    the time grid, the geometry arrays and the index are cut together.
    """
    obs = p.obs[p.obs[:, 0] > p.t[k]].copy()
    obs[:, 5 if p.cell["measurement_type"] == "position" else 6] -= k         # 1-based index into the time grid
    geo = replace(p.geo, **{name: getattr(p.geo, name)[k:] for name in GEOMETRY_HISTORIES})
    return SimpleNamespace(**{**vars(p), "t": p.t[k:], "obs": obs, "geo": geo, "start": x, "p0": cov,
                              "truth": p.truth[k:], "end": p.end - k})


def nonlinearity_index(rest: SimpleNamespace, horizon: int) -> float:
    """nu of the state and covariance in ``rest`` over its next ``horizon`` observations.

    Only the epochs and stations of these observations decide the value: the measured values
    cancel in the second difference.
    """
    obs = rest.obs[:horizon]
    grid = rest.t[: int(np.searchsorted(rest.t, obs[-1, 0])) + 1]
    model = map_driver.whitened_model(
        rest.setup, rest.cell, rest.tol, SimpleNamespace(t_pass_s=grid, obs_data=obs, pass_geo=rest.geo), rest.start)
    _, design = model(np.zeros(6))
    return core.future_nonlinearity(
        lambda d: model(handoff.orbit_frame_coordinates(rest.start + d, rest.start))[0],
        design @ handoff.orbit_frame_jacobian(rest.start, rest.start), rest.p0)


def handover(p: SimpleNamespace, rule: dict[str, Any]) -> dict[str, Any]:
    """Grow the IEKS window until every predeclared condition holds."""
    channels = 3 if p.cell["measurement_type"] == "position" else 4
    trace = {key: np.full(MAX_WINDOWS, np.nan) for key in WINDOW_KEYS}
    out: dict[str, Any] = {"ok": False, "failure": "no handover", **trace}
    sizes = core.window_sizes(p.obs[:, 0], 60.0 * rule["window_step_min"], rule["observations_left_min"])
    for i, count in enumerate(sizes):
        out["windows"] = i + 1
        try:
            fit = _window_fit(p, count)
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError):
            trace["window_converged"][i] = 0.0                                # counted as a window without a solution
            continue
        limit, credible = core.cost_limit(channels * count), stress.is_covariance(fit["p"])
        row = [p.t[fit["k"]] / 60.0, fit["converged"], fit["cost"], limit, credible]
        for key, value in zip(WINDOW_KEYS, row):
            trace[key][i] = float(value)
        if not (fit["converged"] and fit["cost"] <= limit and credible):
            continue
        rest = remaining_problem(p, fit["k"], fit["x"], fit["p"])
        nu = nonlinearity_index(rest, NU_HORIZON)
        trace["window_nu"][i] = nu
        if nu <= rule["accept_when_all"]["nu_max"]:
            return {**out, "ok": True, "failure": "", "rest": rest, "k": fit["k"], "nu": nu, "time_min": row[0],
                    "nees": handoff.orbit_frame_nees(rest.start, rest.truth[0], rest.p0)}
    return out


# --- estimators ------------------------------------------------------------------------------

def _filter(p: SimpleNamespace, spec: dict[str, Any], options: dict[str, Any]) -> dict[str, Any]:
    run = wp11._run_ekf if options["filter"] == "run_lunar_ekf" else wp11._run_srukf
    return run(p, spec, options)


def _short_start(p: SimpleNamespace) -> SimpleNamespace:
    count = int(np.searchsorted(p.obs[:, 0], p.obs[0, 0] + SHORT_WINDOW_S, side="right"))
    fit = _window_fit(p, count)
    return remaining_problem(p, fit["k"], fit["x"], fit["p"])


def _scored(job: Callable[[], tuple[SimpleNamespace, dict[str, Any]]]) -> dict[str, Any]:
    """Run one estimator; every failure is a row with ok = False and its reason."""
    row: dict[str, Any] = {"ok": False, "failure": ""}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        clock = perf_counter()
        try:
            problem, out = job()
            row["elapsed_s"] = perf_counter() - clock
            row.update({k: out[k] for k in ("iterations", "decrement", "start_difference") if k in out})
            if not np.all(np.isfinite(out["x"])):
                row["failure"] = "non-finite state"
            elif not stress.is_covariance(np.asarray(out["p"], float)):
                row["failure"] = "covariance not positive definite"
            else:
                row.update(wp11._score(problem, out), ok=bool(out["ok"]), failure="" if out["ok"] else "not converged")
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as error:
            row.setdefault("elapsed_s", perf_counter() - clock)
            row["failure"], row["ok"] = f"{type(error).__name__}: {error}"[:200], False
        row["warnings"] = len(caught)
    return row


def run_trial(job: tuple[str, int, int]) -> dict[str, dict[str, Any]]:
    """The handover, the reference and all estimators of one cell on one seeded trial."""
    name, base_seed, trial = job
    spec = load_spec()
    p = wp11.build_problem(spec, name, base_seed, trial)
    clock = perf_counter()
    start = handover(p, spec["design"]["handover_rule"])
    start["elapsed_s"] = perf_counter() - clock
    rest = start.pop("rest", None)
    rows = {HANDOVER: start, REF: _scored(lambda: (p, wp11._run_ref(p, spec, {})))}
    for label, options in spec["design"]["estimators"].items():
        if options["start"] == "handover_rule":
            rows[label] = (_scored(lambda: (rest, _filter(rest, spec, options))) if rest is not None else
                           {"ok": False, "failure": "no handover", "elapsed_s": 0.0, "warnings": 0})
            rows[label]["elapsed_s"] += start["elapsed_s"]
        elif options["start"] == "direct":
            rows[label] = _scored(lambda: (p, _filter(p, spec, options)))
        else:
            rows[label] = _scored(lambda: (lambda q: (q, _filter(q, spec, options)))(_short_start(p)))
    return rows


# --- validity controls -----------------------------------------------------------------------

def restart_difference(job: tuple[str, int, int]) -> float:
    """V2: an EKF cut at the handover epoch and restarted against the uninterrupted one (sigma)."""
    name, base_seed, trial = job
    spec = load_spec()
    p = wp11.build_problem(spec, name, base_seed, trial)
    start = handover(p, spec["design"]["handover_rule"])
    if not start["ok"]:
        return float("nan")
    k = start["k"]
    first = SimpleNamespace(**{**vars(p), "t": p.t[: k + 1], "obs": p.obs[p.obs[:, 0] <= p.t[k]]})
    half, whole = wp11._run_ekf(first, spec, {}), wp11._run_ekf(p, spec, {})
    second = wp11._run_ekf(remaining_problem(p, k, half["x"], half["p"]), spec, {})
    return float(np.max(np.abs(second["x"] - whole["x"]) / np.sqrt(np.diag(whole["p"]))))


def linear_theory(name: str) -> dict[str, float]:
    """V4 residual at the truth without noise, and the linear position sigma at the last observation."""
    p = wp11.build_problem(load_spec(), name, 0, None)
    residual, design = wp11._map_model(p, p.start)(np.zeros(6))
    size = np.linalg.norm(design, axis=0)
    inverse = np.linalg.inv(np.linalg.qr(design / size, mode="r")) / size[:, None]
    root = mapcore.orbit_frame_state_jacobian(np.zeros(6), p.start) @ inverse
    _, cov = wp11._transport(p, p.truth[0], root @ root.T, p.t[: p.end + 1])
    return {"residual_at_truth_sigma": float(np.max(np.abs(residual[:-6]))),
            "bound_position_rms_m": float(np.sqrt(np.trace(cov[:3, :3])))}


# --- one cell --------------------------------------------------------------------------------

def _stack_handover(rows: list[dict[str, dict[str, Any]]]) -> dict[str, np.ndarray]:
    keys = ("ok", "time_min", "nu", "nees", "windows", "elapsed_s", *WINDOW_KEYS)
    return {f"{HANDOVER}/{k}": np.array([r[HANDOVER].get(k, np.nan) for r in rows], float) for k in keys}


def _stack_estimator(rows: list[dict[str, dict[str, Any]]], label: str) -> dict[str, np.ndarray]:
    """WP4.11 arrays over trials. The handover time can differ between trials, and every filter ends
    at the same epoch, so the NEES history keeps the last updates that all trials have."""
    common = min((len(r[label]["nees_epoch"]) for r in rows if "nees_epoch" in r[label]), default=0)
    cut = [{label: {k: v[len(v) - common:] if k == "nees_epoch" else v for k, v in r[label].items()}} for r in rows]
    return wp11._stack(cut, label)


def run_cell(pool: ProcessPoolExecutor, spec: dict[str, Any], name: str, base_seed: int, trials: int) -> dict[str, Any]:
    """Arrays of one cell: ``estimator/key`` over trials plus ``control/key``."""
    jobs = [(name, base_seed, i) for i in range(trials)]
    rows = list(pool.map(run_trial, jobs))
    arrays = _stack_handover(rows)
    arrays.update({f"{e}/{k}": v for e in rows[0] if e != HANDOVER for k, v in _stack_estimator(rows, e).items()})
    arrays.update({f"control/{k}": np.array(v) for k, v in pool.submit(linear_theory, name).result().items()})
    checked = jobs[: spec["thresholds"]["control_trials"]]
    if name in CONTROL_CELLS:
        arrays["control/v2_restart_sigma"] = np.array(list(pool.map(restart_difference, checked)))
    if name == CONTROL_CELLS[0]:
        again = list(pool.map(run_trial, checked))
        arrays["control/v5_repeat"] = np.array([wp11._repeatable(a, b) for a, b in zip(rows, again)])
    return arrays


# --- command line ----------------------------------------------------------------------------

def _source_identity() -> str:
    """Hash of everything that decides a number: the predeclaration, the study scripts and the library."""
    files = [PREDECLARATION, *sorted(Path(__file__).parent.glob("wp4_1*.py")), *sorted((ROOT / "src/lunar_od").glob("*.py"))]
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.name.encode() + path.read_bytes().replace(b"\r\n", b"\n"))
    return digest.hexdigest()


def _kernels(name: str) -> list[dict[str, Any]]:
    spec = load_spec()
    return wp11._setup(spec, wp11.resolved_cells(spec)[name])["kernels"]


def _print_cell(name: str, seconds: float, cell: dict[str, Any]) -> None:
    labels = {e: (v["label"], round(v.get("r_mean", float("nan")), 2), v["failed"]) for e, v in cell["estimators"].items()}
    print(name, f"{seconds:.0f} s", "valid" if cell["valid"] else "INVALID", labels,
          {e: g["pass"] for e, g in cell["gates"].items()}, cell["handover"]["time_min"], flush=True)


def _write_record(stem: Path, record: dict[str, Any], results: dict[str, dict[str, np.ndarray]]) -> None:
    per_trial = {f"{n}/{k}": v if k.endswith("/nees") or v.dtype.kind != "f" else v.astype(np.float32)
                 for n, a in results.items() for k, v in a.items() if not k.endswith(wp11.CHECKPOINT_ONLY)}
    np.savez_compressed(stem.with_suffix(".npz"), **per_trial)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], stem.with_suffix(".json"))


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
    everything = wp11.resolved_cells(spec)
    names = list(everything) if confirm else (args.cells or [n for n, c in everything.items() if c["orbit"] == "O1"])
    if not confirm and any(everything[n]["orbit"] != "O1" for n in names):
        parser.error("the held-out orbit is not opened in development")
    trials, identity = design["trials_per_cell"] if confirm else args.trials, _source_identity()
    folder = CHECKPOINTS / f"{args.stage}_{trials}_{identity[:12]}"
    folder.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict[str, np.ndarray]] = {}
    with ProcessPoolExecutor(args.workers, initializer=wp11._lower_priority) as pool:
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
            _print_cell(name, perf_counter() - clock, evaluate(spec, {name: results[name]})["cells"][name])
    summary = evaluate(spec, results)
    record = {
        "id": spec["id"], "stage": args.stage, "trials_per_cell": trials,
        "seed_base": seeds[f"{args.stage}_base"], "source_identity_sha256": identity,
        **summary, **({} if confirm else {"verdict": "NOT_A_VERDICT (development seeds)"}),
        "provenance": {**revision, "python": sys.version.split()[0], "kernels": kernels, "workers": args.workers,
                       "packages": {q: metadata.version(q) for q in ("numpy", "scipy", "spiceypy", "numba")}}}
    _write_record((wp11.base.RESULTS if confirm else folder) / f"wp4_12_ieks_start_{args.stage}", record, results)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
