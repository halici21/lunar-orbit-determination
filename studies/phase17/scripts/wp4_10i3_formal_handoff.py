"""WP4.10-I3 driver: the batch formal handoff of main against the candidate, through the public runner.

Predeclaration: ``studies/phase17/configs/wp4_10i3_formal_handoff_predeclaration.json``.
Scenarios, seeds, thresholds and the decision rule are read from that file. Chains, outliers
and gates are those of the WP4.10-I2 driver, with these changes:

* G4 is measured at every arc that has a prior: from arc 3 on, because arc 2 is inside the
  joint fit of arcs 1 and 2 (arc 2 again when a chain fell back to the WP4.10-I2 path);
* V2 (a) chains the WP4.10-R study arc fit from arc 3 on (amendment A2); its first propagation
  integrates at the joint-fit tolerances, as the candidate does (amendment A3); V2 (b) compares
  with the C2TH development records of base 41010 (amendment A3);
* diagnostics: every trial-arc with NEES/6 above 20, chains that fell back, run time.

    git worktree add --detach <base tree> 820ea35bd13764559d84bca42c75b7a78dee8ad3
    python studies/phase17/scripts/wp4_10i3_formal_handoff.py run development --base-tree <base tree> --trials 20
    python studies/phase17/scripts/wp4_10i3_formal_handoff.py run confirmation --base-tree <base tree>

``development`` uses spent seeds, skips the held-out scenarios and never gives a verdict.
``confirmation`` refuses to run without the recorded owner approval or a clean tree.
Finished chunks of trials are kept in ``--checkpoints``; a restarted run uses them again.
Units: m, m/s, rad, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from importlib import metadata
from pathlib import Path
from typing import Any

import numpy as np

import lunar_od as lod
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i2_formal_handoff as second
import wp4_10i_formal_handoff as first
from lunar_od.estimators import RankDeficientCovarianceError
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
PREDECLARATION = ROOT / "studies/phase17/configs/wp4_10i3_formal_handoff_predeclaration.json"
JOINT = "joint_refit_arcs_1_2"
TAIL_NEES_OVER_6 = 20.0                                              # diagnostic list
#: V2 (b), amendment A3: the C2TH development records of base 41010 (source ef23d29) and their SHA-256.
C2TH_RECORDS = ROOT / "results/wp4_10i3_c2th_41010"
C2TH_SHA256 = {
    "P3_ELLIPTIC": "10ff1db41cb3ebadeb004a2e06e8878e328178fde99a4baf38408e71afccbe55",
    "P5_GLOBAL_BIAS": "574b0c17cead14ae475dfc14ad087b7321ec6a1d20e026bf94a02b7dc7e5c82d",
    "P6_OUTLIERS": "283ec9a5059f2bbea90136e74001aa9e764f787fa6b5567458412235da8a10da",
    "P11_POSITION_OUTLIERS": "28eb2799c84af4a80774930d53cb8b6a68603d09ce931f295193963c70155733",
}
PARITY_BASE, PARITY_TRIALS = 41010, 20
#: V2 (a): process noise of the candidate (1 sigma 0.01 m, 1e-6 m/s; plan decision K2 = A).
Q_I3 = np.diag([0.01**2] * 3 + [1e-6**2] * 3)
Job = tuple[str, dict[str, Any], dict[str, Any], int, str, str]


def load_spec() -> dict[str, Any]:
    return json.loads(PREDECLARATION.read_text(encoding="utf-8"))


def _all_scenarios(design: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {**design["scenarios"], **design["diagnostic_scenarios"]}


def _prior_unit_errors(result: Any, arcs: tuple[Any, ...], setup: dict[str, Any]) -> np.ndarray:
    """G4 of every arc after the first that has a prior; NaN where an arc has none (arc 2 in a joint fit)."""
    forces = (*setup["mu"], setup["ephemeris"].earth_position, setup["ephemeris"].sun_position)
    profile, out = result.numerical_profile, []
    for before, after, arc, following in zip(result.arc_results, result.arc_results[1:], arcs, arcs[1:]):
        if after.prior_covariance is None:
            out.append(np.nan)
            continue
        x0 = first.sc._propagate_hot_start(
            before.estimated_state, float(arc.t_pass_s[0]), float(following.t_pass_s[0]), *forces,
            rtol=profile["handoff_rtol"], atol=profile["handoff_atol"])
        out.append(first._unit_error(after.prior_covariance, np.concatenate([x0, before.estimated_bias])))
    return np.array(out)


def _failed(n: int, refused: bool) -> dict[str, np.ndarray]:
    nan = float("nan")
    return {"error": np.full((n, 6), nan), "nees": np.full(n, nan), "converged": np.zeros(n, bool),
            "iterations": np.zeros(n, int), "unit_error": np.full(n - 1, nan), "has_prior": np.zeros(n - 1, bool),
            "arc_1": np.full((7, 6), nan), "refused": np.array(refused), "prior_dropped": np.zeros(n, bool),
            "rejected": np.zeros(n, int), "joint": np.array(False), "seconds": np.array(nan)}


def run_trial(job: Job) -> dict[str, np.ndarray]:
    """Arrays of one trial; a run that raises gives non-finite numbers, so its gates fail."""
    scenario, variant, n = job[1], job[4], job[1]["arcs"]
    start = time.perf_counter()
    try:
        result, arcs, setup = second.run_chain((*job[:4], first.START_MODE[variant], job[5]))
    except Exception as exc:                 # recorded as refused or failed; the gates reject a failure
        refused = isinstance(exc, RankDeficientCovarianceError)
        print("REFUSED" if refused else "FAILED", "TRIAL", job[0], variant, job[3], repr(exc)[:300], flush=True)
        return _failed(n, refused)
    rows, truth = result.arc_results, [a.truth_state_history_mci[0, :6] for a in arcs]
    covariance = [r.posterior_covariance for r in rows]
    unit = _prior_unit_errors(result, arcs, setup) if variant == "NEW" else np.full(n - 1, np.nan)
    return {
        "error": np.array([r.estimated_state - x for r, x in zip(rows, truth)]),
        "nees": np.array([np.nan if p is None else core.orbit_frame_nees(r.estimated_state, x, p[:6, :6]) / 6.0
                          for r, x, p in zip(rows, truth, covariance)]),
        "converged": np.array([r.algorithmic_success for r in rows]),
        "iterations": np.array([r.stats.iterations for r in rows]),
        "unit_error": unit,
        "has_prior": np.array([r.prior_covariance is not None for r in rows[1:]]),
        "arc_1": np.vstack([rows[0].estimated_state,
                            np.full((6, 6), np.nan) if covariance[0] is None else covariance[0][:6, :6]]),
        "refused": np.array(False),
        "prior_dropped": np.array(["PRIOR_DROPPED" in r.stats.termination_detail for r in rows]),
        "rejected": np.array([r.stats.rejected_components for r in rows]),
        "joint": np.array(result.numerical_profile.get("handoff_first_arc") == JOINT),
        "seconds": np.array(time.perf_counter() - start),
    }


def _sigma_gap(row: Any, other: np.ndarray) -> float:
    """Largest orbit-frame difference of ``other`` from the estimate of ``row``, in its posterior sigmas."""
    x = row.estimated_state
    g = core.orbit_frame_jacobian(x, x)
    sigma = np.sqrt(np.diag(g @ row.posterior_covariance[:6, :6] @ g.T))
    return float(np.max(np.abs(core.orbit_frame_coordinates(other, x)) / sigma))


def study_parity(job: tuple[str, dict[str, Any], dict[str, Any], int]) -> np.ndarray:
    """V2 (a), amendment A2: the WP4.10-R study arc fit chained from arc 3 on, from the production arc-2 report."""
    import wp4_10r_formal_handoff as study
    import wp4_10r_map_core as mapcore
    from lunar_od.arc_handoff import JOINT_FIT_ATOL, JOINT_FIT_RTOL    # NEW tree only

    name, scenario, est, seed = job
    result, arcs, setup = first._run_chain((name, scenario, est, seed, "formal", "srif"))
    eph, rows = setup["ephemeris"], result.arc_results
    x, p, out = rows[1].estimated_state[:6], rows[1].posterior_covariance[:6, :6], []
    tolerances = (JOINT_FIT_RTOL, JOINT_FIT_ATOL)                     # A3: the joint fit's own handover
    for previous, arc, row in zip(arcs[1:], arcs[2:], rows[2:]):
        x0, p0 = first.sc._propagate_formal_handoff(
            x, p, float(previous.t_pass_s[0]), float(arc.t_pass_s[0]), *setup["mu"],
            eph.earth_position, eph.sun_position, Q_I3, rtol=tolerances[0], atol=tolerances[1])
        tolerances = (est["rtol"], est["atol"])
        fit = mapcore.map_fit(study.whitened_model(setup, scenario, est, arc, x0), study.prior_factor(p0, x0),
                              max_iter=est["max_iter"], tol_sigma=est["tol_sigma"])
        x, to_state = mapcore.orbit_frame_state(fit.xi, x0), mapcore.orbit_frame_state_jacobian(fit.xi, x0)
        p = to_state @ fit.covariance @ to_state.T
        out.append(_sigma_gap(row, x))
    return np.array(out)


def c2th_parity(job: tuple[str, dict[str, Any], dict[str, Any], int, int]) -> np.ndarray:
    """V2 (b): production against the C2TH development record of one trial, every arc after the first."""
    name, scenario, settings, seed, index = job
    result, arcs, _ = second.run_chain((name, scenario, settings, seed, "formal", scenario["estimator_type"]))
    with np.load(C2TH_RECORDS / f"{name}.npz") as record:
        error = record["error"][index]
    return np.array([_sigma_gap(row, arc.truth_state_history_mci[0, :6] + e[:6])
                     for row, arc, e in zip(result.arc_results[1:], arcs[1:], error[1:])])


def _c2th_records_intact() -> dict[str, bool]:
    return {name: (C2TH_RECORDS / f"{name}.npz").is_file()
            and hashlib.sha256((C2TH_RECORDS / f"{name}.npz").read_bytes()).hexdigest() == digest
            for name, digest in C2TH_SHA256.items()}


def _parity_arrays(pool: ProcessPoolExecutor, design: dict[str, Any]) -> dict[str, np.ndarray]:
    """V2 (a) on the WP4.10-R scenarios (base 41005) and V2 (b) on four scenarios (base 41010)."""
    intact = _c2th_records_intact()
    if not all(intact.values()):
        raise RuntimeError(f"C2TH development records missing or changed: {intact}")
    spec_r = json.loads(first.STUDY_R.read_text(encoding="utf-8"))["design"]
    seeds_a = [t.seed for t in make_trial_specs(first.PARITY_TRIALS, design["seeds"]["development_bases"][0])]
    seeds_b = [t.seed for t in make_trial_specs(PARITY_TRIALS, PARITY_BASE)]
    a = list(pool.map(study_parity, [(n, s, spec_r["estimator"], seed)
                                     for n, s in spec_r["scenarios"].items() for seed in seeds_a]))
    b = list(pool.map(c2th_parity, [(n, design["scenarios"][n], design["settings"], seed, k)
                                    for n in C2TH_SHA256 for k, seed in enumerate(seeds_b)]))
    out = {f"study/{n}": np.stack(a[i * len(seeds_a):(i + 1) * len(seeds_a)])
           for i, n in enumerate(spec_r["scenarios"])}
    out.update({f"c2th/{n}": np.stack(b[i * PARITY_TRIALS:(i + 1) * PARITY_TRIALS])
                for i, n in enumerate(C2TH_SHA256)})
    return out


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
            arrays = _parity_arrays(pool, design)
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


def _tail(nees: np.ndarray) -> list[list[float]]:
    """Every (trial, arc, NEES/6) after the first arc above TAIL_NEES_OVER_6, 1-based trial and arc."""
    trials, arcs = np.nonzero(nees[:, 1:] > TAIL_NEES_OVER_6)
    return [[int(t) + 1, int(a) + 2, round(float(nees[t, a + 1]), 2)] for t, a in zip(trials, arcs)]


def evaluate(records: dict[str, dict[str, np.ndarray]], name: str, limits: dict[str, Any], seed: int) -> dict[str, Any]:
    """WP4.10-I2 gates and validity, G4 over the arcs that have a prior, and the I3 diagnostics."""
    out = second.evaluate(records, name, limits, seed)
    refused = records["NEW"]["refused"] & records["BASE"]["refused"]
    new = {key: value[~refused] for key, value in records["NEW"].items()}
    measured = new["unit_error"][new["has_prior"]]
    unit = float("inf") if np.isnan(measured).any() or measured.size == 0 else float(measured.max())
    out["gates"]["G4_unit_invariance"] = bool(unit <= limits["unit_invariance_max"])
    out["pass"], out["unit_error_max"] = all(out["gates"].values()), unit
    out["diagnostic"].update({
        "nees_over_6_above_20": {v: _tail(r["nees"]) for v, r in records.items()},
        "chains_without_joint_fit": int((~new["joint"]).sum()),
        "seconds_per_trial_median": {v: float(np.nanmedian(r["seconds"][~refused])) for v, r in records.items()},
        "seconds_total": {v: float(np.nansum(r["seconds"])) for v, r in records.items()}})
    return out


def _check_inputs(args: argparse.Namespace, spec: dict[str, Any], parser: argparse.ArgumentParser) -> dict[str, Any]:
    """Source revisions of both trees, or a refusal."""
    revisions = {"NEW": source_revision(ROOT), "BASE": source_revision(args.base_tree)}
    if revisions["BASE"] != {"git_commit": spec["base"]["commit"], "git_dirty": False}:
        parser.error(f"--base-tree must be a clean checkout of {spec['base']['commit']}")
    if args.stage == "confirmation" and not spec["owner_approval"]:
        parser.error("owner approval is not recorded in the predeclaration; confirmation refused")
    if args.stage == "confirmation" and revisions["NEW"]["git_dirty"] is not False:
        parser.error("confirmation needs a clean committed source tree")
    return revisions


def _parity(launch: Any, limits: dict[str, Any]) -> tuple[dict[str, np.ndarray], dict[str, float], bool]:
    parity = launch(kind="parity", name="parity", variant="NEW")
    worst = {key: float(np.max(value)) for key, value in parity.items()}
    return parity, worst, all(value <= limits["parity_sigma_max"] for value in worst.values())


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

    parity, worst, parity_ok = _parity(launch, limits)
    print("V2", "PASS" if parity_ok else "FAIL", json.dumps(worst), flush=True)
    if args.parity_only:
        return 0 if parity_ok else 1
    two = [t.seed for t in make_trial_specs(first.UNCHANGED_TRIALS, seed_base)]
    modes = {v: launch(kind="unchanged", name=f"unchanged_{seed_base}_{v}", variant=v, seeds=two)
             for v in ("NEW", "BASE")}
    same = {key: bool(np.array_equal(modes["NEW"][key], modes["BASE"][key], equal_nan=True)) for key in modes["NEW"]}
    summary, arrays = {}, {f"parity/{key}": value for key, value in parity.items()}
    for name, scenario in _all_scenarios(design).items():
        if (scenario.get("held_out") and not confirm) or (args.only and name not in args.only):
            continue
        trials = scenario["trials"] if confirm else args.trials
        records = second._records(name, [t.seed for t in make_trial_specs(trials, seed_base)],
                                  lambda **task: launch(**{**task, "name": f"{seed_base}_{task['name']}"}))
        arrays.update({f"{name}/{v}/{key}": value for v, r in records.items() for key, value in r.items()})
        summary[name] = evaluate(records, name, limits, seeds["bootstrap_seed"])
        shown = {k: summary[name][k] for k in ("gates", "V1_pairing", "refused_trials", "rms_ratio_and_upper_bound")}
        print(name, round(summary[name]["variants"]["NEW"]["anees_over_6_max"], 3), json.dumps(shown), flush=True)
    tests_ok, tests = first._tests_gate(args.tests)
    gated = {name: s for name, s in summary.items() if name in design["scenarios"]}
    record = {
        "id": spec["id"], "stage": args.stage,
        "verdict": second.verdict(gated, parity_ok, all(same.values()), tests_ok) if confirm
        else "NOT_A_VERDICT (development, spent seeds)",
        "validity": {"V2_parity": {"max_sigma": worst, "pass": parity_ok}},
        "G6_unchanged_modes": {"bitwise_equal": same, "pass": all(same.values())}, "G7_tests": tests,
        "seed_base": seed_base, "scenarios": gated,
        "diagnostic_scenarios": {name: s for name, s in summary.items() if name not in gated},
        "provenance": {"candidate": revisions["NEW"], "base": revisions["BASE"], "python": sys.version.split()[0],
                       "packages": {p: metadata.version(p) for p in ("numpy", "scipy", "spiceypy", "numba")}}}
    stem = args.out or base.RESULTS / f"wp4_10i3_formal_handoff_{args.stage}"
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
    runner.add_argument("--trials", type=int, default=20, help="development only")
    runner.add_argument("--seed-base", type=int, default=41005, help="development only")
    runner.add_argument("--only", nargs="*", help="development only: scenario names")
    runner.add_argument("--parity-only", action="store_true", help="run V2 and stop (before the freeze)")
    runner.add_argument("--workers", type=int, default=8)
    runner.add_argument("--checkpoints", type=Path, default=ROOT / "results/wp4_10i3_checkpoints")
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
