"""WP4.10-I3 development of candidate C2: fit the first two arcs together, without a prior.

WP4.10-I3 D0 showed that the truncated quadratic loss of a short arc fitted without a prior
often prefers a solution that keeps an outlier: 24 to 32 components cannot tell some outliers
from a state error. C2 gives the no-prior fit more redundancy: arcs 1 and 2 become one
measurement set (their data are joined, unchanged), the batch estimator and the production
first-arc refit run on it, and the first handoff goes to arc 3. Change after the smoke test,
before the full run: the first version joined the two arcs' rows and geometry as they were;
its joint refit did not converge, with a cost near 1e13 even from the true state. Cause: the
two columns after the station hold the sample index in the arc's own grid and the arc number.
The joint geometry is now generated over the whole window, and those two columns come from it. The arc-2 result is the
joint refit propagated to the first epoch of arc 2 (state and covariance, no process noise).
Every later arc is the production M2 handoff with 0.01 m / 1e-6 m/s (approved K2 = A).

This is a study-script prototype on spent seeds (confirmation base 41010, same trials as
WP4.10-I2); no production code is changed and there is no verdict. It is compared with the
WP4.10-I2 handoff at 0.01 m / 1e-6 m/s (Q diagnosis checkpoints) and with today's handoff
(BASE of the WP4.10-I2 confirmation). The predictions and the rule were committed first.

Variant C2W (asked by the owner after C2, ``PREDICTIONS_W``): C2 failed two P3 trials because
the joint refit stopped at the damping limit near its minimum from the cold-start guess. In
C2W the joint fit starts at the batch estimate of arc 1 alone: a start point, not a prior.
C2W runs on base 41010 (all twelve scenarios) and, if its rule holds there, on the spent
base 41008 in the six scenarios of the WP4.10-I2 development record, which holds today's
handoff (BASE) and the WP4.10-I2 candidate at 0.1 m (NEW) for the same trials.

Variant C2T (asked by the owner after C2W, ``PREDICTIONS_T``): C2 and C2W lost one or two
trials each because the cost of the 8 h joint arc carries integration noise; the refit then
sits at its minimum with a decrement just above the stop limit and rejects every step. C2T
is C2 (cold start) with the joint refit integrated 100 times tighter than the handoff limit
(``JOINT_RTOL``, ``JOINT_ATOL``). Every other fit and propagation keeps the handoff tolerances.

Variant C2TH (amendment A3, owner-approved after the spent-seed V2 failure, ``PREDICTIONS_TH``):
C2T with the two propagations of the joint refit (to arc 2 for its report, to arc 3 for its
prior) also at ``JOINT_RTOL`` / ``JOINT_ATOL``; at the handoff tolerances their integration error
reached 0.4-0.7 posterior sigma of the thin joint covariance in P3. Its base-41010 records are
the V2 (b) reference of the WP4.10-I3 driver. From WP4.10-I3 on, production fits arcs 1 and 2
together itself; this script turns that off (``refit_first_arcs`` gives None), so the chain is
the WP4.10-I2 chain with the joined window as its first arc, as when C2, C2W and C2T ran.

Variant C2TA (amendment A4, owner-approved after the V2 result of A3, ``PREDICTIONS_TA``): C2TH
with every later prior propagation at ``JOINT_RTOL`` / ``JOINT_ATOL`` too; at the handoff
tolerances the integration error still reached 0.06 posterior sigma by arc 12 in P3. The arc fits
keep the handoff tolerances. Its base-41010 records are the V2 (b) reference after A4.

    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2W --seed-base 41010
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2W --seed-base 41008
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2T --seed-base 41010
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2T --seed-base 41008
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2TH --seed-base 41010
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2TH --seed-base 41008
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2TA --seed-base 41010
    python studies/phase17/scripts/wp4_10i3_c2_development.py --workers 8 --variant C2TA --seed-base 41008

Units: m, m/s, s; NEES is in orbit-frame coordinates, divided by 6.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np

import lunar_od as lod
import lunar_od.scenarios as scenarios
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
import wp4_10i2_formal_handoff as i2
import wp4_10i2_q_diagnosis as qdiag
from lunar_od.arc_handoff import handoff_tolerances
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
Q = "Q_SMALL"
SCENARIOS = ("P11_POSITION_OUTLIERS", "P6_OUTLIERS", "P10_HELD_OUT_OUTLIERS", "P12_ELLIPTIC_OUTLIERS",
             "P9_HELD_OUT", "P1_RANGE_RATE", "P2_POSITION", "P3_ELLIPTIC", "P4_TWO_WAY_RANGE",
             "P5_GLOBAL_BIAS", "P8_200_KM", "P7_28_DAY_BLS")
#: (variant, seed base) -> (checkpoint folder under results/, record under studies/phase17/results/)
RUNS = {("C2", 41010): ("wp4_10i3_c2", "wp4_10i3_c2_development.json"),
        ("C2W", 41010): ("wp4_10i3_c2w_41010", "wp4_10i3_c2w_41010.json"),
        ("C2W", 41008): ("wp4_10i3_c2w_41008", "wp4_10i3_c2w_41008.json"),
        ("C2T", 41010): ("wp4_10i3_c2t_41010", "wp4_10i3_c2t_41010.json"),
        ("C2T", 41008): ("wp4_10i3_c2t_41008", "wp4_10i3_c2t_41008.json"),
        ("C2TH", 41010): ("wp4_10i3_c2th_41010", "wp4_10i3_c2th_41010.json"),
        ("C2TH", 41008): ("wp4_10i3_c2th_41008", "wp4_10i3_c2th_41008.json"),
        ("C2TA", 41010): ("wp4_10i3_c2ta_41010", "wp4_10i3_c2ta_41010.json"),
        ("C2TA", 41008): ("wp4_10i3_c2ta_41008", "wp4_10i3_c2ta_41008.json")}
#: Integration tolerances of the C2T joint refit: 100 times tighter than HANDOFF_RTOL_MAX = 1e-11 and
#: HANDOFF_ATOL_MAX = 1e-12; the post-hoc check of the C2W failures used these values.
JOINT_RTOL, JOINT_ATOL = 1e-13, 1e-14
SCENARIOS_41008 = ("P11_POSITION_OUTLIERS", "P6_OUTLIERS", "P12_ELLIPTIC_OUTLIERS", "P3_ELLIPTIC",
                   "P4_TWO_WAY_RANGE", "P5_GLOBAL_BIAS")
TRIALS_41008 = 200
DEVELOPMENT_41008 = ROOT / "results/wp4_10i2_checkpoints/development_2580fe80d9cb"
CONFIRMATION = ROOT / "studies/phase17/results/wp4_10i2_formal_handoff_confirmation.npz"
PREDICTIONS = {
    "written": "2026-12-13, before any run of this script",
    "supports_C2": "on base 41010 C2 keeps, in all twelve scenarios, G1 (arc-wise mean NEES/6 <= 1.5 after arc 1), "
                   "G3 (upper bound <= 1.05 against today's handoff; P7 <= 1.5) and G5 (>= 0.95 converged), with no "
                   "more failed trials than the WP4.10-I2 handoff at 0.01 m; only then does a second development base "
                   "(41008) follow, and a predeclaration after it",
    "expected": "P11 arc-2 mean NEES/6 falls from 1.61 to <= 1.2; the other scenarios stay within 0.1 of the "
                "WP4.10-I2 handoff at 0.01 m after arc 2",
    "risks": "P4 (two-way range: the refit of a first arc made P4 worse in WP4.10-I2, F5), P3 and P12 (the cold "
             "start must now converge over an 8 h span of an elliptic orbit), and the arc-2 NEES of P6 and P10, "
             "which is now a no-prior fit",
}
PREDICTIONS_W = {
    "written": "2026-12-13, after the C2 result and before any run of variant C2W",
    "rule_41010": "in all twelve scenarios of base 41010: G1 (arc-wise mean NEES/6 <= 1.5 after arc 1), G3 (upper "
                  "bound <= 1.05 against today's handoff; P7 <= 1.5), G5 (>= 0.95 converged) and no more failed "
                  "trials than the WP4.10-I2 handoff at 0.01 m",
    "rule_41008": "run only if rule_41010 holds; in P3, P4, P5, P6, P11 and P12 of base 41008 (200 trials each): G1, "
                  "G3 against today's handoff, G5, and no more failed trials than the WP4.10-I2 candidate at 0.1 m "
                  "(NEW of its development record) on the same trials",
    "expected": "on 41010 P3 has no failed trial, and every gate value stays within 0.02 of C2 (the start point "
                "changes, not the minimum); the single P6 arc-2 trial with NEES/6 106 remains",
    "risks": "the arc-2 tail of P6 on new trials; a warm start from an arc-1 estimate pulled by outliers may lead "
             "the joint fit to another local minimum than the cold start",
    "then": "if both rules hold, a predeclaration draft follows for a second owner approval",
}
PREDICTIONS_T = {
    "written": "2026-12-13, after the C2W result and before any run of variant C2T",
    "rule_41010": "as for C2W: in all twelve scenarios of base 41010 G1, G3 (P7 <= 1.5), G5 and no more failed "
                  "trials than the WP4.10-I2 handoff at 0.01 m",
    "rule_41008": "run only if rule_41010 holds; as for C2W: P3, P4, P5, P6, P11, P12 of base 41008, G1, G3 against "
                  "today's handoff, G5, and no more failed trials than the WP4.10-I2 candidate at 0.1 m",
    "expected": "no failed trial on 41010 (P3 trials 39 and 73 and P5 trial 47 converge); every gate value stays "
                "within 0.02 of C2; the single P6 arc-2 trial with NEES/6 106 remains",
    "risks": "the arc-2 tail of P6 on new trials; another failure cause than integration noise in trials not yet "
             "seen; a longer run time of the joint refit",
    "then": "if both rules hold, a predeclaration draft follows for a second owner approval",
}
PREDICTIONS_TH = {
    "written": "2026-12-14, after amendment A3 and before any run of variant C2TH",
    "rule_41010": "as for C2T: in all twelve scenarios of base 41010 G1, G3 (P7 <= 1.5), G5 and no more failed "
                  "trials than the WP4.10-I2 handoff at 0.01 m",
    "rule_41008": "run only if rule_41010 holds; as for C2T: P3, P4, P5, P6, P11, P12 of base 41008, G1, G3 against "
                  "today's handoff, G5, and no more failed trials than the WP4.10-I2 candidate at 0.1 m",
    "expected": "no failed trial on either base; every gate value stays within 0.05 of C2T on the same trials; the "
                "P3 arc-3 mean NEES/6 does not rise; the P6 arc-2 tail of 41010 (NEES/6 106) and the P11 arc-6 tail "
                "of 41008 (trial 8, 70.7) remain: they do not come from the handover propagation",
    "risks": "a gate that C2T passed only with the integration noise of its handover",
    "then": "if both rules hold, V2 runs with the C2TH records of base 41010 as the V2 (b) reference; if V2 passes, "
            "the candidate is frozen and the confirmation follows (amendment A3)",
}
PREDICTIONS_TA = {
    "written": "2026-12-14, after amendment A4 and before any run of variant C2TA",
    "rule_41010": PREDICTIONS_T["rule_41010"],
    "rule_41008": PREDICTIONS_T["rule_41008"],
    "expected": "no failed trial on either base; every gate value stays within 0.02 of C2TH on the same trials; the "
                "P6 arc-2 tail of 41010 and the P11 arc-6 tail of 41008 (trial 8) remain",
    "risks": "a gate that C2TH passed only with the integration noise of its later handoffs; a longer run time",
    "then": "if both rules hold, V2 runs with the C2TA records of base 41010 as the V2 (b) reference; if V2 passes, "
            "the candidate is frozen and the confirmation follows (amendment A4)",
}


def merge(setup: dict[str, Any], scenario: dict[str, Any], first: Any, second: Any) -> Any:
    """One arc holding the measurements of two arcs, unchanged, on one even time grid.

    The geometry (time grid, truth, station and Earth states) is generated without noise over
    the whole window from the first sample of ``first`` to the last of ``second``, with the
    samples between the two arcs masked; the measurement rows are those of the two arcs.
    """
    eph, mask = setup["ephemeris"], np.array(setup["mask"], dtype=bool)
    mask[first.end_idx + 1:second.start_idx] = False
    (window,) = lod.build_measurement_arcs(
        scenario["measurement_type"], setup["t_s"], setup["truth"], [first.start_idx], [second.end_idx], mask,
        setup["stations"], eph.earth_position, eph.earth_velocity, setup["et0"], noise=False,
        rng=np.random.default_rng(0), min_samples=base.MIN_SAMPLES)
    rows = np.concatenate([first.obs_data, second.obs_data])
    station = {"position": 4, "range_rate": 5, "two_way_range": 2}[scenario["measurement_type"]]
    # the columns after the station are the sample index in the arc's grid and the arc number:
    # they are taken from the window row with the same epoch and station
    key = {(t, k): i for i, (t, k) in enumerate(window.obs_data[:, [0, station]].tolist())}
    found = [key.get((t, k)) for t, k in rows[:, [0, station]].tolist()]
    if None in found:
        raise ValueError("the joined window misses a measurement epoch of the two arcs")
    rows[:, station + 1:] = window.obs_data[found, station + 1:]
    return dataclasses.replace(window, arc_id=first.arc_id, obs_data=rows)


_REFIT: dict[str, Any] = {}
_TIGHT = {"joint": False}
_HANDOVER: dict[str, Any] = {"epoch": None, "all": False}   # C2TH: first epoch of the window; C2TA: all
_ORIGINAL_REFIT = scenarios.refit_first_arc
_ORIGINAL_PROPAGATE = scenarios._propagate_formal_handoff


def _refit(arc: Any, dynamics: Any, *args: Any) -> Any:
    if _TIGHT["joint"]:                      # C2T: only the joint refit is integrated tighter
        dynamics = dataclasses.replace(dynamics, rtol=JOINT_RTOL, atol=JOINT_ATOL)
    out = _ORIGINAL_REFIT(arc, dynamics, *args)
    _REFIT.update(estimate=out[0][:6].copy(), covariance=out[1][:6, :6].copy())
    return out


def _propagate(x: Any, p: Any, t0: float, t1: float, *args: Any, rtol: float, atol: float, **kwargs: Any) -> Any:
    if _HANDOVER["all"] or t0 == _HANDOVER["epoch"]:   # C2TA: every prior; C2TH: the joint refit's handover
        rtol, atol = JOINT_RTOL, JOINT_ATOL
    return _ORIGINAL_PROPAGATE(x, p, t0, t1, *args, rtol=rtol, atol=atol, **kwargs)


def _install() -> None:
    """Patch the production chain inside a trial only: importing this module (for ``merge``) changes nothing."""
    scenarios.refit_first_arc = _refit
    scenarios._propagate_formal_handoff = _propagate
    scenarios.refit_first_arcs = lambda *args: None   # the WP4.10-I2 chain: the window is the first arc


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, str]) -> dict[str, np.ndarray]:
    """One C2 or C2W chain: arcs 1+2 joined, then the production handoff from arc 3 on."""
    name, scenario, settings, seed, variant = job
    n = scenario["arcs"]
    _install()
    _TIGHT["joint"] = variant in ("C2T", "C2TH", "C2TA")
    _HANDOVER["epoch"], _HANDOVER["all"] = None, variant == "C2TA"
    try:
        setup = base._setup(name, scenario)
        arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
        robust = bool(scenario.get("robust_outlier_rejection"))
        prototype.corrupt({"bias": "bias_mode" in scenario}, arcs, seed)
        if robust:
            i2.add_outliers(arcs, scenario["measurement_type"], seed)
        joined = (merge(setup, scenario, arcs[0], arcs[1]),) + tuple(arcs[2:])
        options = {} if "bias_mode" not in scenario else {
            "bias_mode": scenario["bias_mode"], "initial_bias": np.zeros(len(scenario["true_bias_sigma"]))}
        common = dict(robust_outlier_rejection=robust, max_iter=settings["max_iter"], rtol=settings["rtol"],
                      atol=settings["atol"], process_noise_covariance=qdiag._covariance(qdiag.VARIANTS[Q]),
                      **options)
        start = base._cold_start(seed)
        if variant == "C2W":                 # one arc: the batch estimate of arc 1, no refit, no handoff
            alone = lod.run_batch_arc_sequence(
                arcs[:1], scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
                eph.earth_position, eph.sun_position, cold_start_bank=[start], **common)
            start = alone.arc_results[0].estimated_state - arcs[0].truth_state_history_mci[0, :6]
        _REFIT.clear()
        if variant in ("C2TH", "C2TA"):
            _HANDOVER["epoch"] = float(joined[0].t_pass_s[0])
        result = lod.run_batch_arc_sequence(
            joined, scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
            eph.earth_position, eph.sun_position,
            cold_start_bank=[start] + [np.zeros(6)] * (len(joined) - 1), **common)
        rtol, atol = (JOINT_RTOL, JOINT_ATOL) if variant in ("C2TH", "C2TA") else handoff_tolerances(
            settings["rtol"], settings["atol"])
        x2, p2 = scenarios._propagate_formal_handoff(
            _REFIT["estimate"], _REFIT["covariance"], float(arcs[0].t_pass_s[0]), float(arcs[1].t_pass_s[0]),
            *setup["mu"], eph.earth_position, eph.sun_position, None, rtol=rtol, atol=atol)
    except Exception as exc:                 # recorded as a failed trial
        print("FAILED TRIAL", name, seed, repr(exc)[:300], flush=True)
        return {"error": np.full((n, 6), np.nan), "nees": np.full(n, np.nan), "converged": np.zeros(n, bool)}
    rows, truth = result.arc_results, [a.truth_state_history_mci[0, :6] for a in arcs]
    states = [rows[0].estimated_state, x2] + [r.estimated_state for r in rows[1:]]
    covariances = [rows[0].posterior_covariance[:6, :6], p2] + [r.posterior_covariance[:6, :6] for r in rows[1:]]
    return {
        "error": np.array([x - t for x, t in zip(states, truth)]),
        "nees": np.array([core.orbit_frame_nees(x, t, p) / 6.0 for x, t, p in zip(states, truth, covariances)]),
        "converged": np.array([rows[0].algorithmic_success, True] + [r.algorithmic_success for r in rows[1:]]),
    }


def _records(name: str, scenario: dict[str, Any], settings: dict[str, Any], seeds: list[int],
             pool: ProcessPoolExecutor, variant: str, folder: str) -> dict[str, np.ndarray]:
    out = ROOT / "results" / folder / f"{name}.npz"
    if not out.exists():
        rows = list(pool.map(run_trial, [(name, scenario, settings, s, variant) for s in seeds]))
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out, **{k: np.stack([r[k] for r in rows]) for k in rows[0]})
    with np.load(out) as data:
        return {k: data[k] for k in data.files}


def _development_41008(name: str, variant: str) -> dict[str, np.ndarray]:
    """BASE or NEW (WP4.10-I2 candidate at 0.1 m) of the WP4.10-I2 development record, base 41008."""
    chunks = [np.load(DEVELOPMENT_41008 / f"41008_{name}_{variant}_{i:03d}.npz") for i in range(0, TRIALS_41008, 20)]
    return {k: np.concatenate([c[k] for c in chunks]) for k in ("error", "nees", "converged")}


def _references(name: str, seed_base: int) -> tuple[dict[str, np.ndarray], str, dict[str, np.ndarray]]:
    """Today's handoff, and the WP4.10-I2 handoff the failed trials are compared with (label, record)."""
    if seed_base == 41008:
        return _development_41008(name, "BASE"), "I2_NEW_Q_0.1_m", _development_41008(name, "NEW")
    with np.load(CONFIRMATION) as confirmation:
        reference = {k: confirmation[f"{name}/BASE/{k}"] for k in ("error", "nees", "converged")}
    with np.load(qdiag.CHECKPOINTS / f"{name}_{Q}.npz") as data:
        return reference, "I2_Q_SMALL", {k: data[k] for k in data.files}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--variant", choices=("C2", "C2W", "C2T", "C2TH", "C2TA"), default="C2")
    parser.add_argument("--seed-base", type=int, choices=(41010, 41008), default=41010)
    args = parser.parse_args(argv)
    if (args.variant, args.seed_base) not in RUNS:
        parser.error(f"no run {args.variant} on base {args.seed_base}")
    folder, record = RUNS[args.variant, args.seed_base]
    spec = i2.load_spec()
    design, limits = spec["design"], spec["thresholds"]
    if args.seed_base == design["seeds"]["confirmation_base"]:
        names, trials = SCENARIOS, None
    else:
        names, trials = SCENARIOS_41008, TRIALS_41008
    boot = dict(seed=design["seeds"]["bootstrap_seed"], resamples=limits["bootstrap_resamples"],
                confidence=limits["bootstrap_confidence"])
    summary: dict[str, Any] = {}
    with ProcessPoolExecutor(args.workers) as pool:
        for name in names:
            scenario = design["scenarios"][name]
            seeds = [t.seed for t in make_trial_specs(trials or scenario["trials"], args.seed_base)]
            reference, label, handoff = _references(name, args.seed_base)
            candidate = _records(name, scenario, design["settings"], seeds, pool, args.variant, folder)
            summary[name] = {label: qdiag.summarise(handoff, reference, boot),
                             args.variant: qdiag.summarise(candidate, reference, boot)}
            s = summary[name][args.variant]
            print("done", name, "ratio %.3f / %.3f" % tuple(s["ratio_and_upper_bound_vs_BASE"]),
                  "NEES/6 max %.3f" % s["anees_over_6_max"], "failed", s["failed_trials"], flush=True)
    output = ROOT / "studies/phase17/results" / record
    output.write_text(json.dumps({
        "id": f"WP4.10-I3-{args.variant}-DEVELOPMENT", "kind": "exploratory development, spent seeds, no verdict",
        "variant": args.variant, "seed_base": args.seed_base,
        "process_noise_sigma_position_m_velocity_mps": qdiag.VARIANTS[Q],
        "predictions": {"C2": PREDICTIONS, "C2W": PREDICTIONS_W, "C2T": PREDICTIONS_T,
                        "C2TH": PREDICTIONS_TH, "C2TA": PREDICTIONS_TA}[args.variant],
        "limits": {k: limits[k] for k in ("anees_over_6_per_arc_max", "accuracy_ratio_upper_max",
                                          "accuracy_ratio_upper_max_P7_vs_BASE", "converged_fraction_min")},
        "scenarios": summary, "provenance": {"source": source_revision(ROOT)},
    }, indent=1), encoding="utf-8")
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
