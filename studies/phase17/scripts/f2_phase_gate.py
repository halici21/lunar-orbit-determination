"""F2 phase gate: change of the LRO fit-day residual RMS / mean relative to F2p.

Predeclaration: studies/phase17/configs/f2_phase_gate_predeclaration.json (committed before any number).

Configurations (residuals in SI: range in m, counted Doppler in m/s, reported in mm/s; times TDB s from et0):

* ``--rescore C0 --code-dir <dir>``: F2p's recorded parameter vector, F2 driver exported from 3693519 (historical
  numerics). ``<dir>`` holds that commit's ``studies/phase17/scripts``; its ``src`` must be first on PYTHONPATH.
* ``--rescore C1``: same vector, this checkout, ``use_historical_numerics()`` (legacy 20 s grid, quantised stations).
* ``--rescore C2``: same vector, this checkout, default (qualified) numerics.
* ``--p0``: pre-launch check, F2o's edit list removes exactly 19 fit-day Doppler intervals.
* ``--merge``: reads the parts and the C3 refit (``phase_f2_lro_od.py --f2p`` on the TRF default) and applies
  the predeclared comparison rule.

Only the development fit days 2009-260..262 are built here; the prediction day is scored by the refit itself.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
PRE = "studies/phase17/configs/f2_phase_gate_predeclaration.json"
F2P_RECORD = STUDY / "results" / "phase_f2p_lro_three_day_arc_edited.json"
F2O_RECORD = STUDY / "results" / "phase_f2o_doppler_editing.json"
PARTS = STUDY / "results" / "f2_phase_gate_parts"
OUT = STUDY / "results" / "f2_phase_gate.json"
C3_PATH = REPO / "outputs" / "numerical-core" / "trf" / "phase_f2p_lro_three_day_arc_edited.json"

FIT_DAYS = ("trk/lro_no_01/2009260", "trk/lro_no_01/2009261", "trk/lro_no_01/2009262")
TIGHT_TOL = (1e-12, 1e-13)          # F2k/F2p integrator rtol, atol
DOPPLER_PASS_GAP_S = 600.0          # predeclared Doppler pass split (same gap as F1's range passes)
MIN_PASS_POINTS = 20                # whiteness only for passes with at least this many residuals
THRESHOLD_RANGE_M = 0.010           # 1 % of F2p's fit-day range RMS (1.030 m)
THRESHOLD_DOPPLER_MMPS = 0.020      # 1 % of F2p's fit-day Doppler RMS (2.035 mm/s)
PASS_FLAG_RANGE_M = 0.05            # per-pass report-only flags
PASS_FLAG_DOPPLER_MMPS = 0.10
EXPECTED_FIT_DAY_EDITS = 19
G2_RANGE_RMS_M = 2.0                # predeclared G2 (F2p's own G3 limits)
G2_DOPPLER_RMS_MMPS = 5.0
CONTROL_REL_TOL = 1e-9             # C0 must reproduce the recorded RMS to this relative accuracy
WORKERS = 8


def _load_driver(code_dir: Path | None):
    """Import the F2 driver (and with it phase_f1_lro_residuals) from ``code_dir`` or this checkout."""
    sys.path.insert(0, str(code_dir if code_dir is not None else HERE))
    import phase_f2_lro_od as M  # noqa: E402
    return M


def _f2p_vector() -> np.ndarray:
    """F2p's final parameter vector in the driver's layout [x0 (6), K, biases 103/105/126, Doppler bias, emp]."""
    r = json.loads(F2P_RECORD.read_text(encoding="utf-8"))["runs"]["S1"]
    emp = [r["empirical_mps2"][n] for n in ("C_T", "S_T", "C_N", "S_N")]
    biases = [r["biases_m"][k] for k in ("103", "105", "126")]
    return np.array(r["x0"] + [r["k_srp"]] + biases + [r["doppler_bias_mmps"] * 1e-3] + emp, dtype=float)


def _f2o_edits() -> list:
    o = json.loads(F2O_RECORD.read_text(encoding="utf-8"))
    return [(e["pad"], e["utc"]) for e in o["orbits"]["F2k"]["edited"]]


def lag1(x: np.ndarray) -> float:
    """Lag-1 sample autocorrelation about the pass mean (Box, Jenkins & Reinsel, Time Series Analysis, eq. 2.1.12)."""
    d = np.asarray(x, float) - float(np.mean(x))
    den = float(d @ d)
    return float(d[:-1] @ d[1:]) / den if den > 0.0 else float("nan")


def _stats(x: np.ndarray, scale: float) -> dict:
    x = np.asarray(x, float) * scale
    return dict(n=int(x.size), rms=float(np.sqrt(np.mean(x ** 2))), mean=float(np.mean(x)))


def _pass_block(groups: list[np.ndarray], res: np.ndarray, pads: np.ndarray, scale: float) -> list[dict]:
    out = []
    for idx in groups:
        s = _stats(res[idx], scale)
        s["pad"] = int(pads[idx[0]])
        s["lag1"] = lag1(res[idx]) if idx.size >= MIN_PASS_POINTS else None
        out.append(s)
    return out


def _doppler_passes(pads: np.ndarray, tm: np.ndarray) -> list[np.ndarray]:
    out = []
    for pad in sorted(set(pads.tolist())):
        idx = np.flatnonzero(pads == pad)
        idx = idx[np.argsort(tm[idx])]
        cuts = np.flatnonzero(np.diff(tm[idx]) > DOPPLER_PASS_GAP_S) + 1
        out.extend(np.split(idx, cuts))
    return out


def _whiteness(passes: list[dict]) -> dict:
    vals = [p["lag1"] for p in passes if p["lag1"] is not None]
    return dict(n_passes=len(vals), median_lag1=float(np.median(vals)), max_lag1=float(np.max(vals)))


def metrics(M, pb, p: np.ndarray) -> dict:
    """Fit-day residual metrics of parameter vector ``p`` (range m, Doppler mm/s)."""
    res, _, _ = pb.residual(p, partials=False)
    nr = len(pb.rows)
    rr = res[:nr]
    rd = res[nr:] * M.SIGMA_DOP / M.SIGMA_M          # back to m/s
    rpads = np.array([q for q, _ in pb.rows])
    dpads = np.array([d["pad"] for d in pb.dop])
    tm = np.array([d["tm"] for d in pb.dop])
    rpass = _pass_block(M.F.passes(pb.rows, pb.setup.t3), rr, rpads, 1.0)
    dpass = _pass_block(_doppler_passes(dpads, tm), rd, dpads, 1e3)
    out = dict(range_m=_stats(rr, 1.0), doppler_mmps=_stats(rd, 1e3),
               range_per_pad={str(q): _stats(rr[rpads == q], 1.0) for q in M.PADS},
               doppler_per_pad={str(q): _stats(rd[dpads == q], 1e3) for q in M.PADS if np.any(dpads == q)},
               range_passes=rpass, doppler_passes=dpass,
               whiteness=dict(range=_whiteness(rpass), doppler=_whiteness(dpass)))
    return out


def _git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, check=False).stdout.strip()


def _provenance(code_dir: Path | None) -> dict:
    import numpy
    import scipy
    import spiceypy
    return dict(commit=_git("rev-parse", "HEAD"), dirty=bool(_git("status", "--porcelain")),
                code_dir=None if code_dir is None else str(code_dir),
                python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                spiceypy=spiceypy.__version__, host_cpus=os.cpu_count())


def rescore(label: str, code_dir: Path | None) -> None:
    M = _load_driver(code_dir)
    M.set_tolerance(*TIGHT_TOL)
    if label == "C1":
        M.use_historical_numerics()
    elif label == "C0" and code_dir is None:
        raise SystemExit("C0 needs --code-dir with the 3693519 scripts")
    M.set_doppler_edits(_f2o_edits())
    t0 = time.time()
    pb = M.Problem(300, doppler=True, days=FIT_DAYS, n_emp=len(M.EMP_NAMES))
    try:
        pb.attach_pool(WORKERS)
        out = metrics(M, pb, _f2p_vector())
    finally:
        pb.close_pool()
    out.update(label=label, predeclaration=PRE, elapsed_s=time.time() - t0, provenance=_provenance(code_dir),
               numerics=dict(grid_s=float(pb.grid[1] - pb.grid[0]), rtol=M.RTOL, atol=M.ATOL,
                             exact_epoch_stations=getattr(M.F, "EXACT_EPOCH_STATIONS", False)))
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / f"{label}.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(dict(label=label, range_m=out["range_m"], doppler_mmps=out["doppler_mmps"]), indent=1))


def pre_launch() -> None:
    """P0: the edit list removes exactly the 19 fit-day intervals F2p removed (6851 -> 6832)."""
    M = _load_driver(None)
    n_all = len(M.Problem(300, doppler=True, days=FIT_DAYS, n_emp=len(M.EMP_NAMES)).dop)
    M.set_doppler_edits(_f2o_edits())
    n_edit = len(M.Problem(300, doppler=True, days=FIT_DAYS, n_emp=len(M.EMP_NAMES)).dop)
    out = dict(n_unedited=n_all, n_edited=n_edit, removed=n_all - n_edit,
               passed=n_all - n_edit == EXPECTED_FIT_DAY_EDITS)
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / "P0.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out))


def label(delta: float, threshold: float) -> str:
    """Predeclared rule: unchanged within the threshold, improved below it, degraded above it."""
    if abs(delta) <= threshold:
        return "unchanged"
    return "improved" if delta < 0.0 else "degraded"


def compare(base: dict, new: dict) -> dict:
    """Gated labels of ``new`` against ``base`` (RMS change; change of |mean|)."""
    out = {}
    for key, thr in (("range_m", THRESHOLD_RANGE_M), ("doppler_mmps", THRESHOLD_DOPPLER_MMPS)):
        d_rms = new[key]["rms"] - base[key]["rms"]
        d_mean = abs(new[key]["mean"]) - abs(base[key]["mean"])
        out[f"{key}_rms"] = dict(delta=d_rms, label=label(d_rms, thr))
        out[f"{key}_mean"] = dict(delta_abs_mean=d_mean, label=label(d_mean, thr))
    for key, thr in (("range_per_pad", THRESHOLD_RANGE_M), ("doppler_per_pad", THRESHOLD_DOPPLER_MMPS)):
        for pad, b in base.get(key, {}).items():
            n = new[key][pad]
            d_mean = abs(n["mean"]) - abs(b["mean"])
            out[f"{key}_{pad}_mean"] = dict(delta_abs_mean=d_mean, label=label(d_mean, thr),
                                            delta_rms=n["rms"] - b["rms"])
    return out


def pass_flags(base: dict, new: dict) -> dict:
    """Report only: passes whose RMS moves by more than the flag size (passes matched by order)."""
    out = {}
    for key, flag, scale in (("range_passes", PASS_FLAG_RANGE_M, 1.0), ("doppler_passes", PASS_FLAG_DOPPLER_MMPS, 1.0)):
        b, n = base.get(key), new.get(key)
        if not b or not n or len(b) != len(n):
            out[key] = None
            continue
        d = np.array([y["rms"] - x["rms"] for x, y in zip(b, n)]) * scale
        out[key] = dict(n_passes=len(d), n_flagged=int(np.sum(np.abs(d) > flag)), max_abs_delta=float(np.max(np.abs(d))))
    return out


def _c3_from_refit() -> dict | None:
    if not C3_PATH.exists():
        return None
    raw = C3_PATH.read_bytes()
    run = json.loads(raw.decode("utf-8"))
    for r in run["runs"].values():
        r.pop("final_linearization", None)   # 3.6 MB whitened Jacobian; the full file is identified by its hash
    run["source"] = dict(path=str(C3_PATH.relative_to(REPO)).replace("\\", "/"), sha256=hashlib.sha256(raw).hexdigest(),
                         omitted_fields=["runs.S1.final_linearization"])
    return run


def _parameter_changes(f2p: dict, c3: dict) -> dict:
    """Report only: change of each estimated parameter, in F2p's formal sigma; epoch state in m and m/s."""
    out = dict(k_srp=(c3["k_srp"] - f2p["k_srp"]) / f2p["k_srp_sigma"],
               doppler_bias=(c3["doppler_bias_mmps"] - f2p["doppler_bias_mmps"]) / f2p["doppler_bias_sigma_mmps"])
    for pad, s in f2p["bias_sigma_m"].items():
        out[f"range_bias_{pad}"] = (c3["biases_m"][pad] - f2p["biases_m"][pad]) / s
    for name, s in f2p["empirical_sigma_mps2"].items():
        out[f"emp_{name}"] = (c3["empirical_mps2"][name] - f2p["empirical_mps2"][name]) / s
    dx = np.array(c3["x0"]) - np.array(f2p["x0"])
    return dict(in_f2p_sigma=out, epoch_position_change_m=float(np.linalg.norm(dx[:3])),
                epoch_velocity_change_mps=float(np.linalg.norm(dx[3:])), epoch_state_delta=dx.tolist())


def _gates(p0: dict | None, c3: dict, headline: dict) -> dict:
    """Predeclared gates P0, G1 (certified STATIONARY), G2 (post-fit RMS limits), G3 (no gated metric degraded)."""
    g1 = (c3.get("solver") == "trf" and c3.get("status") == "STATIONARY"
          and bool((c3.get("numerical_diagnostics") or {}).get("stationary")))
    g2 = c3["postfit_rms_m"] <= G2_RANGE_RMS_M and c3["doppler_postfit_rms_mmps"] <= G2_DOPPLER_RMS_MMPS
    degraded = sorted(k for k, v in headline.items() if v["label"] == "degraded")
    gates = dict(P0=bool(p0 and p0["passed"]), G1=g1, G2=g2, G3=not degraded, G3_degraded_metrics=degraded)
    gates["verdict"] = "PASS" if all(gates[k] for k in ("P0", "G1", "G2", "G3")) else "FAIL"
    return gates


def merge() -> None:
    rec = json.loads(F2P_RECORD.read_text(encoding="utf-8"))["runs"]["S1"]
    parts = {k: json.loads((PARTS / f"{k}.json").read_text(encoding="utf-8"))
             for k in ("P0", "C0", "C1", "C2") if (PARTS / f"{k}.json").exists()}
    c0 = parts.get("C0")
    control = None
    if c0 is not None:
        e_r = abs(c0["range_m"]["rms"] - rec["postfit_rms_m"]) / rec["postfit_rms_m"]
        e_d = abs(c0["doppler_mmps"]["rms"] - rec["doppler_postfit_rms_mmps"]) / rec["doppler_postfit_rms_mmps"]
        control = dict(rel_err_range_rms=e_r, rel_err_doppler_rms=e_d,
                       n_doppler_match=c0["doppler_mmps"]["n"] == rec["n_doppler"],
                       passed=e_r <= CONTROL_REL_TOL and e_d <= CONTROL_REL_TOL)
    base = c0 if control and control["passed"] else dict(
        range_m=dict(rms=rec["postfit_rms_m"], mean=float("nan")),
        doppler_mmps=dict(rms=rec["doppler_postfit_rms_mmps"], mean=float("nan")))
    out = dict(predeclaration=PRE, f2p_record=dict(range_rms_m=rec["postfit_rms_m"],
                                                   doppler_rms_mmps=rec["doppler_postfit_rms_mmps"],
                                                   n_doppler=rec["n_doppler"], status=rec["status"]),
               control_C0=control, parts=parts,
               attribution=dict(C1_vs_C0=compare(c0, parts["C1"]) if c0 and "C1" in parts else None,
                                C2_vs_C1=compare(parts["C1"], parts["C2"]) if {"C1", "C2"} <= set(parts) else None),
               pass_flags=dict(C1_vs_C0=pass_flags(c0 or {}, parts.get("C1", {})),
                               C2_vs_C1=pass_flags(parts.get("C1", {}), parts.get("C2", {}))))
    c3 = _c3_from_refit()
    if c3 is not None:
        out["C3_refit"] = c3
        if (PARTS / "C3.json").exists():
            c3m = json.loads((PARTS / "C3.json").read_text(encoding="utf-8"))
            out["parts"]["C3"] = c3m
            out["attribution"]["C3_vs_C2"] = compare(parts["C2"], c3m)
            out["headline_C3_vs_F2p"] = compare(base, c3m)
            out["pass_flags"]["C3_vs_C0"] = pass_flags(c0 or {}, c3m)
            out["C3_parameters_vs_F2p"] = _parameter_changes(rec, c3["runs"]["S1"])
            out["gates"] = _gates(parts.get("P0"), c3["runs"]["S1"], out["headline_C3_vs_F2p"])
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"written {OUT}")


def rescore_c3() -> None:
    """C3 metrics: the refit's own final vector rescored with the same metric code (default numerics)."""
    M = _load_driver(None)
    M.set_doppler_edits(_f2o_edits())
    r = json.loads(C3_PATH.read_text(encoding="utf-8"))["runs"]["S1"]
    emp = [r["empirical_mps2"][n] for n in M.EMP_NAMES]
    p = np.array(r["x0"] + [r["k_srp"]] + [r["biases_m"][k] for k in ("103", "105", "126")]
                 + [r["doppler_bias_mmps"] * 1e-3] + emp, dtype=float)
    pb = M.Problem(300, doppler=True, days=FIT_DAYS, n_emp=len(M.EMP_NAMES))
    t0 = time.time()
    try:
        pb.attach_pool(WORKERS)
        out = metrics(M, pb, p)
    finally:
        pb.close_pool()
    out.update(label="C3", predeclaration=PRE, elapsed_s=time.time() - t0, provenance=_provenance(None))
    (PARTS / "C3.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(dict(label="C3", range_m=out["range_m"], doppler_mmps=out["doppler_mmps"]), indent=1))


def repair_check() -> None:
    """Driver repair check: with emp = 0 the empirical propagation equals production propagate_state
    (DOP853, shadow events) bit for bit over the first 2 h of F2p's arc, at F2p's state and K."""
    M = _load_driver(None)
    from lunar_od.dynamics import propagate_state
    from lunar_od.srp import SRPOptions
    pb = M.Problem(300, doppler=False, days=FIT_DAYS[:1], n_emp=len(M.EMP_NAMES))
    p = _f2p_vector()
    t = pb.grid[: int(7200.0 / (pb.grid[1] - pb.grid[0])) + 1]
    emp = pb._propagate_empirical(t, p[:6], float(p[6]), np.zeros(len(M.EMP_NAMES)))
    ref = propagate_state(t, p[:6], pb.mu_m, pb.mu_e, pb.mu_s, pb.eph.earth_position, pb.eph.sun_position,
                          srp=SRPOptions(k_srp_m2_per_kg=float(p[6])), rtol=pb.rtol, atol=pb.atol,
                          harmonic_model=pb.model, harmonic_epoch_et0=pb.setup.et0, method="DOP853",
                          shadow_events=True)
    diff = float(np.max(np.abs(np.asarray(emp) - np.asarray(ref))))
    out = dict(max_abs_difference=diff, bitwise_equal=diff == 0.0, n_epochs=int(t.size))
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / "repair_check.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out))


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    argv = sys.argv
    if "--repair-check" in argv:
        repair_check()
    elif "--p0" in argv:
        pre_launch()
    elif "--rescore" in argv:
        lab = argv[argv.index("--rescore") + 1]
        if lab not in ("C0", "C1", "C2", "C3"):
            raise SystemExit("--rescore takes C0, C1, C2 or C3")
        if lab == "C3":
            rescore_c3()
        else:
            cd = Path(argv[argv.index("--code-dir") + 1]) if "--code-dir" in argv else None
            rescore(lab, cd)
    elif "--merge" in argv:
        merge()
    else:
        raise SystemExit(__doc__)
