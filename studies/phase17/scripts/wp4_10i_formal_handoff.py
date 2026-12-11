"""WP4.10-I driver: today's batch formal handoff against the candidate, through the public runner.

Predeclaration: ``studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.json``.
Scenarios, seeds, thresholds and the decision rule are read from that file. Each variant
runs ``run_batch_arc_sequence`` in its own process with ``lunar_od`` from its own source
tree; truth, arcs, noise and cold starts come from the WP4.10 driver of this tree.

    git worktree add --detach <base tree> b0af51e
    python studies/phase17/scripts/wp4_10i_formal_handoff.py run development --base-tree <base tree> --trials 8
    python studies/phase17/scripts/wp4_10i_formal_handoff.py run confirmation --base-tree <base tree>

``development`` uses spent seeds, skips the held-out scenario and never gives a verdict.
``confirmation`` refuses to run without the recorded owner approval or a clean tree.
Finished chunks of trials are kept in ``--checkpoints``; a restarted run uses them again.
Units: m, m/s, rad, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np

import lunar_od as lod
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
from lunar_od import scenarios as sc
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.json"
STUDY_R = ROOT / "studies/phase17/configs/wp4_10r_formal_handoff_predeclaration.json"
START_MODE = {"NEW": "formal", "BASE": "formal", "HOT": "hot"}
CHUNK = 20                                  # trials per checkpoint file
PARITY_TRIALS, UNCHANGED_TRIALS = 20, 2     # V2 and G6
UNCHANGED = [(e, m) for e in ("bls_lm", "srif") for m in ("cold", "hot")] + [
    ("ukf", m) for m in ("cold", "hot", "formal")]
Job = tuple[str, dict[str, Any], dict[str, Any], int, str, str]


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def _run_chain(job: Job) -> tuple[Any, tuple[Any, ...], dict[str, Any]]:
    """One seeded chain through the public runner: (scenario result, arcs, setup)."""
    name, scenario, settings, seed, start_mode, estimator = job
    setup = base._setup(name, scenario)
    arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
    robust = bool(scenario.get("robust_outlier_rejection"))
    prototype.corrupt({"bias": "bias_mode" in scenario, "outliers": robust}, arcs, seed)
    options = {} if "bias_mode" not in scenario else {
        "bias_mode": scenario["bias_mode"], "initial_bias": np.zeros(len(scenario["true_bias_sigma"]))}
    result = lod.run_batch_arc_sequence(
        arcs, scenario["measurement_type"], start_mode, estimator, *setup["mu"],
        eph.earth_position, eph.sun_position, robust_outlier_rejection=robust,
        cold_start_bank=[base._cold_start(seed)] + [np.zeros(6)] * (len(arcs) - 1),
        max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"], **options)
    return result, arcs, setup


def _unit_error(covariance: np.ndarray, reference: np.ndarray) -> float:
    """G4: normalised change of the production prior information when P is in km and mm/s."""
    from lunar_od.arc_handoff import prior_sqrt_information

    state = np.array([1e-3] * 3 + [1e3] * 3)
    bias = np.array([1e-3, 1e3, 1.0, 1.0][: reference.size - 6])
    units, to_si = np.concatenate([state, bias]), np.concatenate([[1.0] * 3, [1e-3, 1e3, 1e3], bias])
    a = prior_sqrt_information(covariance, reference)
    b = prior_sqrt_information(covariance * np.outer(units, units), reference * units) * to_si
    a, b = a.T @ a, b.T @ b
    d = np.sqrt(np.diag(a))
    return float(np.max(np.abs(a - b) / d[:, None] / d[None, :]))


def _prior_unit_errors(result: Any, arcs: tuple[Any, ...], setup: dict[str, Any]) -> list[float]:
    """:func:`_unit_error` of every handed-over covariance, about the propagated estimate."""
    forces = (*setup["mu"], setup["ephemeris"].earth_position, setup["ephemeris"].sun_position)
    profile, out = result.numerical_profile, []
    for before, after, arc, following in zip(result.arc_results, result.arc_results[1:], arcs, arcs[1:]):
        x0 = sc._propagate_hot_start(
            before.estimated_state, float(arc.t_pass_s[0]), float(following.t_pass_s[0]), *forces,
            rtol=profile["handoff_rtol"], atol=profile["handoff_atol"])
        out.append(_unit_error(after.prior_covariance, np.concatenate([x0, before.estimated_bias])))
    return out


def run_trial(job: Job) -> dict[str, np.ndarray]:
    """Arrays of one trial; a run that raises gives non-finite numbers, so its gates fail."""
    scenario, variant = job[1], job[4]
    try:
        result, arcs, setup = _run_chain((*job[:4], START_MODE[variant], job[5]))
    except Exception as exc:                 # recorded as a failed trial; the gates reject it
        print("FAILED TRIAL", job[0], variant, job[3], repr(exc), flush=True)
        n, nan = scenario["arcs"], float("nan")
        return {"error": np.full((n, 6), nan), "nees": np.full(n, nan), "converged": np.zeros(n, bool),
                "iterations": np.zeros(n, int), "unit_error": np.full(n - 1, nan), "arc_1": np.full((7, 6), nan)}
    rows = result.arc_results
    truth = [a.truth_state_history_mci[0, :6] for a in arcs]
    nees = [float("nan") if r.posterior_covariance is None else core.orbit_frame_nees(
        r.estimated_state, x, r.posterior_covariance[:6, :6]) / 6.0 for r, x in zip(rows, truth)]
    first = rows[0].posterior_covariance
    return {
        "error": np.array([r.estimated_state - x for r, x in zip(rows, truth)]),
        "nees": np.array(nees),
        "converged": np.array([r.algorithmic_success for r in rows]),
        "iterations": np.array([r.stats.iterations for r in rows]),
        "unit_error": np.array(_prior_unit_errors(result, arcs, setup)) if variant == "NEW"
        else np.full(len(rows) - 1, np.nan),
        "arc_1": np.vstack([rows[0].estimated_state, np.full((6, 6), np.nan) if first is None else first[:6, :6]]),
    }


def parity(job: tuple[str, dict[str, Any], dict[str, Any], int]) -> np.ndarray:
    """V2: production against the WP4.10-R study solver per arc, in orbit-frame posterior sigmas."""
    import wp4_10r_formal_handoff as study

    name, scenario, settings, seed = job
    result, arcs, _ = _run_chain((name, scenario, settings, seed, "formal", "srif"))
    reference = study.run_trial((name, scenario, settings, seed, "M2_MAP_QSMALL", False))
    out = []
    for row, arc, error in zip(result.arc_results, arcs, reference["error"]):
        x, g = row.estimated_state, core.orbit_frame_jacobian(row.estimated_state, row.estimated_state)
        sigma = np.sqrt(np.diag(g @ row.posterior_covariance @ g.T))
        other = arc.truth_state_history_mci[0, :6] + error
        out.append(np.max(np.abs(core.orbit_frame_coordinates(other, x)) / sigma))
    return np.array(out)


def unchanged_modes(job: Job) -> np.ndarray:
    """G6: states and covariances of every arc in a mode that the candidate must not change."""
    rows = _run_chain(job)[0].arc_results
    return np.concatenate([np.concatenate([r.estimated_state, r.estimated_bias] + (
        [] if r.posterior_covariance is None else [r.posterior_covariance.ravel()])) for r in rows])


def _study_settings(spec_r: dict[str, Any]) -> list[tuple[str, dict[str, Any], dict[str, Any], int]]:
    settings = spec_r["design"]["estimator"]
    seeds = make_trial_specs(PARITY_TRIALS, load_spec()["design"]["seeds"]["development_base"])
    return [(n, s, settings, t.seed) for n, s in spec_r["design"]["scenarios"].items() for t in seeds]


def work(task: dict[str, Any], out: Path, workers: int) -> None:
    """Worker process entry: compute one task with the ``lunar_od`` found first on the path."""
    expected = Path(task["tree"]).resolve()
    if expected not in Path(lod.__file__).resolve().parents:
        raise RuntimeError(f"lunar_od was imported from {lod.__file__}, not from {expected}")
    spec = load_spec()
    design = spec["design"]
    with ProcessPoolExecutor(min(workers, task["size"])) as pool:
        if task["kind"] == "trials":
            s = design["scenarios"][task["scenario"]]
            jobs = [(task["scenario"], s, design["settings"], seed, task["variant"], s["estimator_type"])
                    for seed in task["seeds"]]
            rows = list(pool.map(run_trial, jobs))
            arrays = {key: np.stack([row[key] for row in rows]) for key in rows[0]}
        elif task["kind"] == "parity":
            study_jobs = _study_settings(json.loads(STUDY_R.read_text(encoding="utf-8")))
            arrays = {"parity": np.stack(list(pool.map(parity, study_jobs)))}
        else:
            s = design["scenarios"]["P1_RANGE_RATE"]
            jobs = [("P1_RANGE_RATE", s, design["settings"], seed, mode, estimator)
                    for estimator, mode in UNCHANGED for seed in task["seeds"]]
            keys = [f"{estimator}/{mode}/{seed}" for estimator, mode in UNCHANGED for seed in task["seeds"]]
            arrays = dict(zip(keys, pool.map(unchanged_modes, jobs)))
    temporary = out.with_suffix(".part.npz")
    np.savez_compressed(temporary, **arrays)
    temporary.replace(out)


def _launch(task: dict[str, Any], trees: dict[str, Path], folder: Path, workers: int) -> dict[str, np.ndarray]:
    """Run one task in the tree it names, or load its finished checkpoint."""
    tree = trees["BASE" if task["variant"] == "BASE" else "NEW"]
    out = folder / (task["name"] + ".npz")
    if not out.exists():
        env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "PYTHONPATH": os.pathsep.join(
            [str(tree / "src"), str(ROOT), str(Path(__file__).parent)])}
        env.setdefault("LUNAR_OD_KERNEL_DIR", str(Path(lod.spice_loader.resolve_kernel_dir())))
        argument = json.dumps({**task, "tree": str(tree)})
        subprocess.run([sys.executable, __file__, "work", "--task", argument, "--out", str(out),
                        "--workers", str(workers)], env=env, check=True, cwd=ROOT)
        print("done", task["name"], flush=True)
    with np.load(out) as data:
        return {key: data[key] for key in data.files}


def evaluate(records: dict[str, dict[str, np.ndarray]], name: str, limits: dict[str, Any], seed: int) -> dict[str, Any]:
    """Validity and gates G1 to G5 of one scenario; records are stacked over trials."""
    rms = {v: base._rms_position(r) for v, r in records.items()}
    per_arc = {v: r["nees"][:, 1:].mean(axis=0) for v, r in records.items()}
    converged = {v: r["converged"][:, 1:].mean(axis=0) for v, r in records.items()}
    boot = dict(seed=seed, resamples=limits["bootstrap_resamples"], confidence=limits["bootstrap_confidence"])
    cap = {v: limits["accuracy_ratio_upper_max"] for v in ("BASE", "HOT")}
    if name.startswith("P7"):
        cap["BASE"] = limits["accuracy_ratio_upper_max_P7_vs_BASE"]
    ratios = {v: core.accuracy_ratio_upper(rms["NEW"], rms[v], **boot) for v in cap}
    unit = float(records["NEW"]["unit_error"].max())
    gates = {
        "G1_not_overconfident": bool(per_arc["NEW"].max() <= limits["anees_over_6_per_arc_max"]),
        "G2_not_overconservative": bool(per_arc["NEW"].mean() >= limits["anees_over_6_mean_min"]),
        "G3_accuracy": bool(all(ratios[v][1] <= cap[v] for v in cap)),
        "G4_unit_invariance": bool(unit <= limits["unit_invariance_max"]),
        "G5_convergence": bool(converged["NEW"].min() >= limits["converged_fraction_min"]),
    }
    return {
        "trials": int(rms["NEW"].size),
        "V1_pairing": bool(np.array_equal(records["NEW"]["arc_1"], records["BASE"]["arc_1"])),
        "defect_seen": bool(not per_arc["BASE"].max() <= limits["anees_over_6_per_arc_max"]),
        "gates": gates, "pass": all(gates.values()),
        "rms_ratio_and_upper_bound": {f"NEW/{v}": list(ratios[v]) for v in cap},
        "unit_error_max": unit,
        "variants": {v: {
            "anees_over_6_per_arc": per_arc[v].tolist(), "anees_over_6_max": float(per_arc[v].max()),
            "anees_over_6_mean": float(per_arc[v].mean()), "arc_1_anees_over_6": float(r["nees"][:, 0].mean()),
            "rms_position_m_median": float(np.median(rms[v])),
            "converged_fraction_worst_arc": float(converged[v].min()),
            "iterations_max": int(r["iterations"][:, 1:].max())} for v, r in records.items()}}


def verdict(scenarios: dict[str, dict[str, Any]], parity_ok: bool, unchanged_ok: bool, tests_ok: bool | None) -> str:
    """The predeclared rule; ``tests_ok`` is None while the test tiers (G7) are not recorded."""
    if not (parity_ok and all(s["V1_pairing"] for s in scenarios.values())):
        return "INVALID_SETUP"
    if not any(s["defect_seen"] for s in scenarios.values()):
        return "DEFECT_NOT_REPRODUCED"
    if not (unchanged_ok and all(s["pass"] for s in scenarios.values())) or tests_ok is False:
        return "NOT_QUALIFIED"
    return "PENDING_G7" if tests_ok is None else "QUALIFIED_FOR_PRODUCTION"


def _tests_gate(path: Path | None) -> tuple[bool | None, dict[str, Any] | None]:
    """G7 from a record ``{commit, tiers: {commit|pr|nightly: {passed: bool, ...}}, changed_assertions}``."""
    if path is None:
        return None, None
    record = json.loads(path.read_text(encoding="utf-8"))
    return all(record["tiers"][t]["passed"] for t in ("commit", "pr", "nightly")), record


def run(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    spec, confirm = load_spec(), args.stage == "confirmation"
    revisions = {"NEW": source_revision(ROOT), "BASE": source_revision(args.base_tree)}
    if revisions["BASE"] != {"git_commit": spec["base_commit"], "git_dirty": False}:
        parser.error(f"--base-tree must be a clean checkout of {spec['base_commit']}")
    if confirm and not spec["owner_approval"]:
        parser.error("owner approval is not recorded in the predeclaration; confirmation refused")
    if confirm and revisions["NEW"]["git_dirty"] is not False:
        parser.error("confirmation needs a clean committed source tree")
    design, limits = spec["design"], spec["thresholds"]
    trees = {"NEW": ROOT, "BASE": args.base_tree.resolve()}
    folder = args.checkpoints / f"{args.stage}_{revisions['NEW']['git_commit'][:12]}"
    folder.mkdir(parents=True, exist_ok=True)
    seed_base = design["seeds"][f"{args.stage}_base"]

    def launch(**task: Any) -> dict[str, np.ndarray]:
        return _launch({"size": args.workers, **task}, trees, folder, args.workers)

    parity_sigma = launch(kind="parity", name="parity", variant="NEW")["parity"]
    two = [t.seed for t in make_trial_specs(UNCHANGED_TRIALS, seed_base)]
    modes = {v: launch(kind="unchanged", name=f"unchanged_{v}", variant=v, seeds=two) for v in ("NEW", "BASE")}
    same = {key: bool(np.array_equal(modes["NEW"][key], modes["BASE"][key], equal_nan=True)) for key in modes["NEW"]}
    summary, arrays = {}, {"parity": parity_sigma}
    for name, scenario in design["scenarios"].items():
        if scenario["held_out"] and not confirm:
            continue
        seeds = [t.seed for t in make_trial_specs(scenario["trials"] if confirm else args.trials, seed_base)]
        records = {}
        for v in ("NEW", "BASE", "HOT"):
            parts = [launch(kind="trials", name=f"{name}_{v}_{i:03d}", scenario=name, variant=v,
                            seeds=seeds[i:i + CHUNK], size=min(CHUNK, len(seeds) - i))
                     for i in range(0, len(seeds), CHUNK)]
            records[v] = {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}
            arrays.update({f"{name}/{v}/{key}": value for key, value in records[v].items()})
        summary[name] = evaluate(records, name, limits, design["seeds"]["bootstrap_seed"])
        print(name, json.dumps({k: summary[name][k] for k in ("gates", "V1_pairing", "rms_ratio_and_upper_bound")}),
              flush=True)
    tests_ok, tests = _tests_gate(args.tests)
    parity_ok = bool(parity_sigma.max() <= limits["parity_sigma_max"])
    record = {
        "id": spec["id"], "stage": args.stage,
        "verdict": verdict(summary, parity_ok, all(same.values()), tests_ok) if confirm
        else "NOT_A_VERDICT (development, spent seeds)",
        "validity": {"V2_parity": {"max_sigma": float(parity_sigma.max()), "pass": parity_ok}},
        "G6_unchanged_modes": {"bitwise_equal": same, "pass": all(same.values())}, "G7_tests": tests,
        "seed_base": seed_base, "scenarios": summary,
        "provenance": {"candidate": revisions["NEW"], "base": revisions["BASE"], "python": sys.version.split()[0],
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}}}
    stem = args.out or base.RESULTS / f"wp4_10i_formal_handoff_{args.stage}"
    np.savez_compressed(stem.with_suffix(".npz"), **arrays)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(record["verdict"], stem.with_suffix(".json"))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    worker = commands.add_parser("work", help="internal: one task in one source tree")
    worker.add_argument("--task", type=json.loads, required=True)
    worker.add_argument("--out", type=Path, required=True)
    worker.add_argument("--workers", type=int, required=True)
    runner = commands.add_parser("run")
    runner.add_argument("stage", choices=("development", "confirmation"))
    runner.add_argument("--base-tree", type=Path, required=True)
    runner.add_argument("--trials", type=int, default=8, help="development only")
    runner.add_argument("--workers", type=int, default=8)
    runner.add_argument("--checkpoints", type=Path, default=ROOT / "results/wp4_10i_checkpoints")
    runner.add_argument("--tests", type=Path, help="G7 record of the test tiers")
    runner.add_argument("--out", type=Path, help="output stem; default studies/phase17/results/...")
    args = parser.parse_args(argv)
    if args.command == "work":
        work(args.task, args.out, args.workers)
        return 0
    return run(args, runner)


if __name__ == "__main__":
    raise SystemExit(main())
