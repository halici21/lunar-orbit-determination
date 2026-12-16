"""WP4.10-I2 driver: today's batch formal handoff against the repaired one, through the public runner.

Predeclaration: ``studies/phase17/configs/wp4_10i2_formal_handoff_predeclaration.json``.
Scenarios, seeds, thresholds and the decision rule are read from that file. Gates G1 to G6
are those of the WP4.10-I driver. New here: outliers on every measurement type, trials that
the first-arc estimator refuses, scenarios that are only diagnostic, and parity with the
WP4.10-I2 prototype.

    git worktree add --detach <base tree> 2a21e55
    python studies/phase17/scripts/wp4_10i2_formal_handoff.py run development --base-tree <base tree> --trials 24
    python studies/phase17/scripts/wp4_10i2_formal_handoff.py run confirmation --base-tree <base tree>

``development`` uses spent seeds, skips the held-out scenarios and never gives a verdict.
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
import wp4_10i_formal_handoff as first
from lunar_od.estimators import RankDeficientCovarianceError
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_10i2_formal_handoff_predeclaration.json"
PARITY_SCENARIOS = ("P5_GLOBAL_BIAS", "P6_OUTLIERS")             # V2 (b)
COMPONENTS = {"position": 3, "range_rate": 4, "two_way_range": 1}     # per measurement row
Job = tuple[str, dict[str, Any], dict[str, Any], int, str, str]


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def add_outliers(arcs: tuple[Any, ...], measurement_type: str, seed: int) -> None:
    """The outlier model of WP4.10-I for every measurement type (the same draws for range rate)."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, 9]))
    columns = slice(1, 1 + COMPONENTS[measurement_type])
    for arc in arcs:
        weights = prototype.WEIGHTS[measurement_type](arc.obs_data, arc.pass_geo)
        sigma = 1.0 / np.sqrt(weights).reshape(arc.obs_data.shape[0], -1)
        hit = rng.random(sigma.shape) < prototype.OUTLIER_FRACTION
        arc.obs_data[:, columns] += (hit * sigma * rng.choice([-1.0, 1.0], sigma.shape)
                                     * rng.uniform(*prototype.OUTLIER_SIGMAS, sigma.shape))


def run_chain(job: Job) -> tuple[Any, tuple[Any, ...], dict[str, Any]]:
    """One seeded chain through the public runner: (scenario result, arcs, setup)."""
    name, scenario, settings, seed, start_mode, estimator = job
    setup = base._setup(name, scenario)
    arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
    robust = bool(scenario.get("robust_outlier_rejection"))
    prototype.corrupt({"bias": "bias_mode" in scenario}, arcs, seed)
    if robust:
        add_outliers(arcs, scenario["measurement_type"], seed)
    options = {} if "bias_mode" not in scenario else {
        "bias_mode": scenario["bias_mode"], "initial_bias": np.zeros(len(scenario["true_bias_sigma"]))}
    result = lod.run_batch_arc_sequence(
        arcs, scenario["measurement_type"], start_mode, estimator, *setup["mu"],
        eph.earth_position, eph.sun_position, robust_outlier_rejection=robust,
        cold_start_bank=[base._cold_start(seed)] + [np.zeros(6)] * (len(arcs) - 1),
        max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"], **options)
    return result, arcs, setup


def run_trial(job: Job) -> dict[str, np.ndarray]:
    """Arrays of one trial; a run that raises gives non-finite numbers, so its gates fail."""
    scenario, variant, n = job[1], job[4], job[1]["arcs"]
    try:
        result, arcs, setup = run_chain((*job[:4], first.START_MODE[variant], job[5]))
    except Exception as exc:                 # recorded as refused or failed; the gates reject a failure
        refused = isinstance(exc, RankDeficientCovarianceError)
        print("REFUSED" if refused else "FAILED", "TRIAL", job[0], variant, job[3], repr(exc)[:300], flush=True)
        nan = float("nan")
        return {"error": np.full((n, 6), nan), "nees": np.full(n, nan), "converged": np.zeros(n, bool),
                "iterations": np.zeros(n, int), "unit_error": np.full(n - 1, nan), "arc_1": np.full((7, 6), nan),
                "refused": np.array(refused), "prior_dropped": np.zeros(n, bool), "rejected": np.zeros(n, int)}
    rows, truth = result.arc_results, [a.truth_state_history_mci[0, :6] for a in arcs]
    covariance = [r.posterior_covariance for r in rows]
    return {
        "error": np.array([r.estimated_state - x for r, x in zip(rows, truth)]),
        "nees": np.array([np.nan if p is None else core.orbit_frame_nees(r.estimated_state, x, p[:6, :6]) / 6.0
                          for r, x, p in zip(rows, truth, covariance)]),
        "converged": np.array([r.algorithmic_success for r in rows]),
        "iterations": np.array([r.stats.iterations for r in rows]),
        "unit_error": np.array(first._prior_unit_errors(result, arcs, setup)) if variant == "NEW"
        else np.full(n - 1, np.nan),
        "arc_1": np.vstack([rows[0].estimated_state,
                            np.full((6, 6), np.nan) if covariance[0] is None else covariance[0][:6, :6]]),
        "refused": np.array(False),
        "prior_dropped": np.array(["PRIOR_DROPPED" in r.stats.termination_detail for r in rows]),
        "rejected": np.array([r.stats.rejected_components for r in rows]),
    }


def prototype_parity(job: tuple[str, dict[str, Any], dict[str, Any], int]) -> np.ndarray:
    """V2 (b): production against the prototype per arc after the first, in posterior sigmas."""
    import wp4_10i2_exploratory as repair

    name, scenario, settings, seed = job
    result = run_chain((name, scenario, settings, seed, "formal", scenario["estimator_type"]))[0]
    how, rule = repair.FINAL.split("/")
    other = next(iter(repair.run_trial((name, scenario, settings, seed, ((how, rule),), 40, 1e-12), True).values()))
    out = []
    for row, state in zip(result.arc_results[1:], other[1:]):
        x = row.estimated_state
        g = core.orbit_frame_jacobian(x, x)
        sigma = np.sqrt(np.diag(g @ row.posterior_covariance[:6, :6] @ g.T))
        out.append(np.max(np.abs(core.orbit_frame_coordinates(state, x)) / sigma))
    return np.array(out)


def _all_scenarios(design: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {**design["scenarios"], **design["diagnostic_scenarios"]}


def work(task: dict[str, Any], out: Path, workers: int) -> None:
    """Worker process entry: compute one task with the ``lunar_od`` found first on the path."""
    expected = Path(task["tree"]).resolve()
    if expected not in Path(lod.__file__).resolve().parents:
        raise RuntimeError(f"lunar_od was imported from {lod.__file__}, not from {expected}")
    design = load_spec()["design"]
    scenarios, settings = _all_scenarios(design), design["settings"]
    with ProcessPoolExecutor(workers) as pool:
        if task["kind"] == "trials":
            s = scenarios[task["scenario"]]
            rows = list(pool.map(run_trial, [
                (task["scenario"], s, settings, seed, task["variant"], s["estimator_type"]) for seed in task["seeds"]]))
            arrays = {key: np.stack([row[key] for row in rows]) for key in rows[0]}
        elif task["kind"] == "parity":
            study = first._study_settings(json.loads(first.STUDY_R.read_text(encoding="utf-8")))
            seeds = [t.seed for t in make_trial_specs(first.PARITY_TRIALS, design["seeds"]["development_bases"][0])]
            jobs = [(name, scenarios[name], settings, seed) for name in PARITY_SCENARIOS for seed in seeds]
            arrays = {"study": np.stack(list(pool.map(first.parity, study)))[:, 1:],
                      "prototype": np.stack(list(pool.map(prototype_parity, jobs)))}
        else:
            s = scenarios["P1_RANGE_RATE"]
            keys = [(e, m, seed) for e, m in first.UNCHANGED for seed in task["seeds"]]
            jobs = [("P1_RANGE_RATE", s, settings, seed, m, e) for e, m, seed in keys]
            arrays = {"/".join(map(str, k)): v for k, v in zip(keys, pool.map(first.unchanged_modes, jobs))}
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
    """Validity and gates of one scenario without the trials that both source trees refuse."""
    refused = records["NEW"]["refused"] & records["BASE"]["refused"]
    kept = {v: {key: value[~refused] for key, value in r.items()} for v, r in records.items()}
    out = first.evaluate(kept, name, limits, seed)
    return {**out, "refused_trials": int(refused.sum()),
            "refused_inside_limit": bool(refused.mean() <= limits["refused_fraction_max"]),
            "diagnostic": {"failed_trials": {v: int(np.isnan(r["error"]).any(axis=(1, 2)).sum())
                                             for v, r in kept.items()},
                           "priors_dropped": int(kept["NEW"]["prior_dropped"].sum()),
                           "trials_with_a_dropped_prior": int(kept["NEW"]["prior_dropped"].any(axis=1).sum()),
                           "rejected_components": int(kept["NEW"]["rejected"].sum())}}


def verdict(scenarios: dict[str, dict[str, Any]], parity_ok: bool, unchanged_ok: bool, tests_ok: bool | None) -> str:
    """The predeclared rule over the gated scenarios; the diagnostic ones must not be passed in."""
    if not all(s["refused_inside_limit"] for s in scenarios.values()):
        return "INVALID_SETUP"
    return first.verdict(scenarios, parity_ok, unchanged_ok, tests_ok)


def _records(name: str, seeds: list[int], launch: Any) -> dict[str, dict[str, np.ndarray]]:
    """Arrays per variant, stacked over the chunks of trials."""
    records = {}
    for v in first.START_MODE:
        parts = [launch(kind="trials", name=f"{name}_{v}_{i:03d}", scenario=name, variant=v,
                        seeds=seeds[i:i + first.CHUNK]) for i in range(0, len(seeds), first.CHUNK)]
        records[v] = {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}
    return records


def _check_inputs(args: argparse.Namespace, spec: dict[str, Any], parser: argparse.ArgumentParser) -> dict[str, Any]:
    """Source revisions of both trees, or a refusal."""
    revisions = {"NEW": source_revision(ROOT), "BASE": source_revision(args.base_tree)}
    if revisions["BASE"] != {"git_commit": spec["base_commit"], "git_dirty": False}:
        parser.error(f"--base-tree must be a clean checkout of {spec['base_commit']}")
    if args.stage == "confirmation" and not spec["owner_approval"]:
        parser.error("owner approval is not recorded in the predeclaration; confirmation refused")
    if args.stage == "confirmation" and revisions["NEW"]["git_dirty"] is not False:
        parser.error("confirmation needs a clean committed source tree")
    return revisions


def run(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    spec, confirm = load_spec(), args.stage == "confirmation"
    revisions = _check_inputs(args, spec, parser)
    design, limits, seeds = spec["design"], spec["thresholds"], spec["design"]["seeds"]
    trees = {"NEW": ROOT, "BASE": args.base_tree.resolve()}
    folder = args.checkpoints / f"{args.stage}_{revisions['NEW']['git_commit'][:12]}"
    folder.mkdir(parents=True, exist_ok=True)
    seed_base = seeds["confirmation_base"] if confirm else args.seed_base
    if not confirm and seed_base not in seeds["development_bases"]:
        parser.error(f"development uses the spent bases {seeds['development_bases']} only")

    def launch(**task: Any) -> dict[str, np.ndarray]:
        return _launch(task, trees, folder, args.workers)

    parity = launch(kind="parity", name="parity", variant="NEW")
    two = [t.seed for t in make_trial_specs(first.UNCHANGED_TRIALS, seed_base)]
    modes = {v: launch(kind="unchanged", name=f"unchanged_{seed_base}_{v}", variant=v, seeds=two)
             for v in ("NEW", "BASE")}
    same = {key: bool(np.array_equal(modes["NEW"][key], modes["BASE"][key], equal_nan=True)) for key in modes["NEW"]}
    summary, arrays = {}, {f"parity/{key}": value for key, value in parity.items()}
    for name, scenario in _all_scenarios(design).items():
        if (scenario.get("held_out") and not confirm) or (args.only and name not in args.only):
            continue
        trials = scenario["trials"] if confirm else args.trials
        records = _records(name, [t.seed for t in make_trial_specs(trials, seed_base)],
                           lambda **task: launch(**{**task, "name": f"{seed_base}_{task['name']}"}))
        arrays.update({f"{name}/{v}/{key}": value for v, r in records.items() for key, value in r.items()})
        summary[name] = evaluate(records, name, limits, seeds["bootstrap_seed"])
        shown = {k: summary[name][k] for k in ("gates", "V1_pairing", "refused_trials", "rms_ratio_and_upper_bound")}
        print(name, round(summary[name]["variants"]["NEW"]["anees_over_6_max"], 3), json.dumps(shown), flush=True)
    tests_ok, tests = first._tests_gate(args.tests)
    worst = {key: float(value.max()) for key, value in parity.items()}
    parity_ok = all(value <= limits["parity_sigma_max"] for value in worst.values())
    gated = {name: s for name, s in summary.items() if name in design["scenarios"]}
    record = {
        "id": spec["id"], "stage": args.stage,
        "verdict": verdict(gated, parity_ok, all(same.values()), tests_ok) if confirm
        else "NOT_A_VERDICT (development, spent seeds)",
        "validity": {"V2_parity": {"max_sigma": worst, "pass": parity_ok}},
        "G6_unchanged_modes": {"bitwise_equal": same, "pass": all(same.values())}, "G7_tests": tests,
        "seed_base": seed_base, "scenarios": gated,
        "diagnostic_scenarios": {name: s for name, s in summary.items() if name not in gated},
        "provenance": {"candidate": revisions["NEW"], "base": revisions["BASE"], "python": sys.version.split()[0],
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}}}
    stem = args.out or base.RESULTS / f"wp4_10i2_formal_handoff_{args.stage}"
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
    runner.add_argument("--trials", type=int, default=24, help="development only")
    runner.add_argument("--seed-base", type=int, default=41005, help="development only")
    runner.add_argument("--only", nargs="*", help="development only: scenario names")
    runner.add_argument("--workers", type=int, default=8)
    runner.add_argument("--checkpoints", type=Path, default=ROOT / "results/wp4_10i2_checkpoints")
    runner.add_argument("--tests", type=Path, help="G7 record of the test tiers")
    runner.add_argument("--out", type=Path, help="output stem; default studies/phase17/results/...")
    args = parser.parse_args(argv)
    if args.command == "work":
        work(args.task, args.out, args.workers)
        return 0
    if args.stage == "confirmation" and args.only:
        runner.error("--only is for development; the confirmation runs every scenario")
    return run(args, runner)


if __name__ == "__main__":
    raise SystemExit(main())
