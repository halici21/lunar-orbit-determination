"""F3 WP3.2 S2-C: the measured values behind gates C_G1-C_G4 and the informational records.

Predeclaration: studies/phase17/configs/wp3_2_s2c_lunar_radiation_144_predeclaration.json (f01eee4).
Reuses the geometry, oracles and metrics of tests/test_wp3_2_lunar_radiation.py. The dense check C_G4(d) computes
the adaptive reference once per sample and compares three rules with it: production (Sun-aligned, 144 nodes), the
S2-B rule (Sun-aligned, 72 nodes) and the C6 study kernel (seed basis, 72 nodes).

usage: python wp3_2_s2c_gates.py OUT.json
"""
from __future__ import annotations

import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
for extra in (ROOT, ROOT / "studies" / "phase17" / "scripts"):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

import lunar_od.lunar_radiation as lr  # noqa: E402
import phase_c6_lunar_radiation as C6  # noqa: E402
from lunar_od.lunar_j2_model import use_lunar_j2_model  # noqa: E402
from lunar_od.lunar_radiation import LunarRadiationOptions  # noqa: E402
from tests import test_wp3_2_lunar_radiation as M  # noqa: E402

S2B_RULE = LunarRadiationOptions(n_phi=72)
THRESHOLDS = dict(c_g1=1e-13, c_g2=1e-12, c_g3_cs=1e-10, c_g3_ref=1e-12, c_g3_py=1e-12, c_g4_closed=1e-10,
                  c_g4_transverse=1e-12, c_g4_grid=3e-4, c_g4_dense=3e-4, l_g6_pos=1e-5, l_g6_phi=1e-8,
                  l_g6_effect=0.1)


def _rel(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def c_g1():
    return dict(production_worst=float(M.mirror_residuals(M.make_samples()).max()))


def c_g2():
    return dict(production_worst=float(M.switch_jumps().max()))


def c_g3():
    cs, ref, py = M.gradient_errors(M.make_samples())
    return dict(complex_step=cs, reference_vs_production=ref, python_fallback=py)


def c_g4():
    closed = {f"{int(a / 1e3)}km": M.closed_form_errors(a) for a in M.ALTITUDES_AB}
    grid = M.accuracy_errors()
    r, s = M.make_samples()
    dense = dict(production=[], s2b_72=[], c6=[])
    for i in range(r.shape[0]):
        ref = M._adaptive_reference(r[i], s[i])
        dense["production"].append(_rel(lr.lunar_radiation_acceleration_per_k(r[i], s[i], M.LRP), ref))
        dense["s2b_72"].append(_rel(lr.lunar_radiation_acceleration_per_k(r[i], s[i], S2B_RULE), ref))
        dense["c6"].append(_rel(C6.acceleration_kernel(r[i], s[i])[0], ref))
    summary = {name: dict(worst=float(max(v)), median=float(np.median(v)), count_above_3e_4=int(sum(e > 3e-4 for e in v)),
                          worst_sample=int(np.argmax(v)))
               for name, v in dense.items()}
    return dict(closed_forms=closed, grid_worst=max(e for _, _, e in grid), dense=summary,
                dense_production_all=dense["production"])


def near_line():
    return dict(production_worst=float(M.near_aligned_gradient_errors().max()))


def cost():
    r = np.array([1.8374e6, 1e3, 2e3])
    s = np.array([1.5e11, 1e9, 0.0])
    out = {}
    for label, options in (("n_phi_72", S2B_RULE), ("n_phi_144", M.LRP)):
        for name, fn in (("value_us", lr.lunar_radiation_acceleration_per_k),
                         ("value_and_gradient_us", lr.lunar_radiation_acceleration_and_gradient_per_k)):
            fn(r, s, options)
            t0 = time.perf_counter()
            for _ in range(2000):
                fn(r, s, options)
            out[f"{label}_{name}"] = (time.perf_counter() - t0) / 2000 * 1e6
    return out


def l_g6():
    out = {}
    with use_lunar_j2_model("iau_mean_pole_legacy"):          # the model the L_G6 tests run on
        for harmonics in (False, True):
            for tide in (False, True):
                pos, phi, effect = M.path_differences(harmonics, tide)
                out[f"harmonics_{harmonics}_tide_{tide}"] = dict(position_vs_6_state_m=pos,
                                                                 phi_vs_48_relative=phi, lrp_effect_6h_m=effect)
    return out


def _git(*args):
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as exc:
        return f"unavailable: {exc}"


def verdicts(result):
    t = result["thresholds"]
    g3, g4 = result["C_G3"], result["C_G4"]
    closed_ok = all(e["night"] <= t["c_g4_closed"] and e["subsolar_radial"] <= t["c_g4_closed"]
                    and e["subsolar_transverse"] <= t["c_g4_transverse"]
                    and e["night_reference"] <= t["c_g4_closed"] and e["subsolar_reference"] <= t["c_g4_closed"]
                    for e in g4["closed_forms"].values())
    l_g6 = {name: ("PASS" if max(c["position_vs_6_state_m"].values()) <= t["l_g6_pos"]
                   and max(c["phi_vs_48_relative"].values()) <= t["l_g6_phi"]
                   and c["lrp_effect_6h_m"] > t["l_g6_effect"] else "FAIL")
            for name, c in result["L_G6_informational"].items()}
    return {
        "C_G1": "PASS" if result["C_G1"]["production_worst"] <= t["c_g1"] else "FAIL",
        "C_G2": "PASS" if result["C_G2"]["production_worst"] <= t["c_g2"] else "FAIL",
        "C_G3": "PASS" if (g3["complex_step"] <= t["c_g3_cs"] and g3["reference_vs_production"] <= t["c_g3_ref"]
                           and g3["python_fallback"] <= t["c_g3_py"]) else "FAIL",
        "C_G4": "PASS" if (closed_ok and g4["grid_worst"] <= t["c_g4_grid"]
                           and g4["dense"]["production"]["worst"] <= t["c_g4_dense"]) else "FAIL",
        "L_G6_informational_cases": l_g6,
    }


def main(path):
    import numba
    import scipy
    result = dict(predeclaration="studies/phase17/configs/wp3_2_s2c_lunar_radiation_144_predeclaration.json "
                                 "(f01eee4)",
                  commit=_git("rev-parse", "HEAD"), src_status=_git("status", "--porcelain", "--", "src"),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  numba=numba.__version__, kernel_compiled=hasattr(lr._kernel, "py_func"), n_phi=M.LRP.n_phi)
    for name, fn in (("C_G1", c_g1), ("C_G2", c_g2), ("C_G3", c_g3), ("C_G4", c_g4),
                     ("near_line_informational", near_line), ("cost_informational", cost),
                     ("L_G6_informational", l_g6)):
        t0 = time.perf_counter()
        result[name] = fn()
        shown = {k: v for k, v in result[name].items() if k != "dense_production_all"}
        print(name, json.dumps(shown)[:700], f"({time.perf_counter() - t0:.1f} s)", flush=True)
    result["thresholds"] = THRESHOLDS
    result["verdicts"] = verdicts(result)
    print(json.dumps(result["verdicts"]))
    Path(path).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
