"""WP4.13 driver: is the SR-UKF long-arc optimism the integration error of its sigma points?

Predeclaration: ``studies/phase17/configs/wp4_13_srukf_long_arc_predeclaration.json``.
Cells, estimators, seeds and thresholds are read from that file. The problem, the MAP reference
and the scores are those of the WP4.11 driver.

    python studies/phase17/scripts/wp4_13_srukf_long_arc.py development --trials 2
    python studies/phase17/scripts/wp4_13_srukf_long_arc.py confirmation --workers 8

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
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
from typing import Any

import wp4_11_filter_stress_matrix as wp11          # first: it limits the BLAS threads before numpy loads

import numpy as np

from lunar_od.ekf import run_lunar_ekf
from lunar_od.filters import UnscentedTransformConfig, run_lunar_ukf
from lunar_od.run_provenance import source_revision

import wp4_10r_map_core as mapcore
import wp4_11_stress_core as stress
import wp4_13_long_arc_core as core
from wp4_13_long_arc_evaluation import REF, evaluate

ROOT = wp11.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_13_srukf_long_arc_predeclaration.json"
CHECKPOINTS = ROOT / "outputs/wp4_13"
REPEAT_CELL = "S4"                      # V5


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


# --- one trial -------------------------------------------------------------------------------

def _run_filter(p: SimpleNamespace, options: dict[str, Any]) -> dict[str, Any]:
    """EKF or SR-UKF with the predeclared tolerances; no process noise, no adaptive option."""
    tol = {"rtol": options["rtol"], "atol": options["atol"]}
    if options["filter"] == "run_lunar_ekf":
        out = run_lunar_ekf(p.t, p.obs, p.start, p.p0, p.geo, *p.forces, **tol)
    else:
        out = run_lunar_ukf(p.t, p.obs, p.start, p.p0, p.geo, *p.forces, **tol,
                            config=UnscentedTransformConfig(alpha=options["alpha"]),
                            use_stm_linearization=bool(options.get("use_stm_linearization", False)))
    return {"x": out.final_state[:6], "p": out.final_covariance[:6, :6], "ok": True, "filter": out}


def _run_one(p: SimpleNamespace, spec: dict[str, Any], label: str, options: dict[str, Any]) -> tuple[dict[str, Any], Any]:
    """Score one estimator; a failure is a row with ok = False. Returns the row and the raw covariance."""
    row: dict[str, Any] = {"ok": False, "failure": ""}
    covariance = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        clock = perf_counter()
        try:
            out = wp11._run_ref(p, spec, {}) if label == REF else _run_filter(p, options)
            row["elapsed_s"] = perf_counter() - clock
            row.update({k: out[k] for k in ("iterations", "decrement", "start_difference") if k in out})
            if not np.all(np.isfinite(out["x"])):
                row["failure"] = "non-finite state"
            elif not stress.is_covariance(np.asarray(out["p"], float)):
                row["failure"] = "covariance not positive definite"
            else:
                row.update(wp11._score(p, out), ok=bool(out["ok"]), failure="" if out["ok"] else "not converged")
                covariance = np.asarray(out["p"], float)
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as error:
            row.setdefault("elapsed_s", perf_counter() - clock)          # counted and reported as a failed run
            row["failure"] = f"{type(error).__name__}: {error}"[:200]
            row["ok"] = False
        row["warnings"] = len(caught)
    return row, covariance


def run_trial(job: tuple[str, int, int]) -> dict[str, dict[str, Any]]:
    """REF and every estimator of the predeclaration on one seeded trial of one cell."""
    name, base_seed, trial = job
    spec = load_spec()
    p = wp11.build_problem(spec, name, base_seed, trial)
    rows, covariances = {}, {}
    for label, options in {REF: {}, **spec["design"]["estimators"]}.items():
        rows[label], covariances[label] = _run_one(p, spec, label, options)
    reference = covariances.get("EKF")
    for label, covariance in covariances.items():
        if label.startswith("SRUKF"):
            usable = covariance is not None and reference is not None
            rows[label]["eigen_vs_ekf"] = (core.generalised_eigenvalues(covariance, reference) if usable
                                           else np.full(6, np.nan))
    return rows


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

def _stack(rows: list[dict[str, dict[str, Any]]], label: str) -> dict[str, np.ndarray]:
    out = wp11._stack(rows, label)
    if any("eigen_vs_ekf" in r[label] for r in rows):
        out["eigen_vs_ekf"] = np.array([r[label].get("eigen_vs_ekf", np.full(6, np.nan)) for r in rows])
    return out


def run_cell(pool: ProcessPoolExecutor, spec: dict[str, Any], name: str, base_seed: int, trials: int) -> dict[str, Any]:
    """Arrays of one cell: ``estimator/key`` over trials plus ``control/key``."""
    jobs = [(name, base_seed, i) for i in range(trials)]
    rows = list(pool.map(run_trial, jobs))
    arrays = {f"{e}/{k}": v for e in rows[0] for k, v in _stack(rows, e).items()}
    arrays.update({f"control/{k}": np.array(v) for k, v in pool.submit(linear_theory, name).result().items()})
    if name == REPEAT_CELL:
        again = list(pool.map(run_trial, jobs[: spec["thresholds"]["control_trials"]]))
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
          {e: g["pass"] for e, g in cell["gates"].items()}, flush=True)


def _write_record(stem: Path, record: dict[str, Any], results: dict[str, dict[str, np.ndarray]]) -> None:
    per_trial = {f"{n}/{k}": v if k.endswith("/nees") or v.dtype.kind != "f" else v.astype(np.float32)
                 for n, a in results.items() for k, v in a.items() if not k.endswith(wp11.CHECKPOINT_ONLY)}
    per_trial.update({f"{n}/{k}_mean": np.nanmean(v, axis=0) for n, a in results.items() for k, v in a.items()
                      if k.endswith("nees_epoch")})
    np.savez_compressed(stem.with_suffix(".npz"), **per_trial)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], record.get("mechanism", {}).get("verdict"), stem.with_suffix(".json"))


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
    _write_record((wp11.base.RESULTS if confirm else folder) / f"wp4_13_srukf_long_arc_{args.stage}", record, results)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
