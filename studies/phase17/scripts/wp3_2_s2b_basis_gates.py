"""F3 WP3.2 S2-B: the measured values behind gates B_G1-B_G5 and the informational L_G6 re-run.

Predeclaration: studies/phase17/configs/wp3_2_s2b_lunar_radiation_basis_predeclaration.json (b434013).
Reuses the geometry, oracles and metrics of tests/test_wp3_2_lunar_radiation.py, so the recorded numbers are the
ones the tests compare with their thresholds. Also records, as information only, the same B_G1 and B_G2
quantities for the C6 study kernel (the size of the removed defect).

usage: python wp3_2_s2b_basis_gates.py OUT.json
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
from tests import test_wp3_2_lunar_radiation as M  # noqa: E402

THRESHOLDS = dict(b_g1=1e-13, b_g2=1e-12, b_g3_cs=1e-10, b_g3_ref=1e-12, b_g3_py=1e-12, b_g3_near=1e-10,
                  b_g4_closed=1e-10, b_g4_transverse=1e-12, b_g4_grid=3e-4, b_g5=3e-4, b_g5_py=1e-12,
                  l_g6_pos=1e-5, l_g6_phi=1e-8, l_g6_effect=0.1)


def _c6(r, s):
    return C6.acceleration_kernel(r, s)[0]


def b_g1():
    samples = M.make_samples()
    r, s = samples
    c6 = [abs(_c6(r[i], s[i]) @ M._mirror_normal(r[i], s[i])) / np.linalg.norm(_c6(r[i], s[i]))
          for i in range(r.shape[0])]
    return dict(production_worst=float(M.mirror_residuals(samples).max()), c6_worst=float(max(c6)),
                c6_median=float(np.median(c6)))


def b_g2():
    c6 = []
    for r0, t, s in M.make_switch_cone_cases():
        rp, rm = r0 + 1e-3 * t, r0 - 1e-3 * t
        c6.append(float(np.linalg.norm(_c6(rp, s) - _c6(rm, s)) / np.linalg.norm(_c6(r0, s))))
    return dict(production_worst=float(M.switch_jumps().max()), c6_jump_worst=float(max(c6)),
                c6_jump_median=float(np.median(c6)))


def b_g3():
    cs, ref, py = M.gradient_errors(M.make_samples())
    return dict(complex_step=cs, reference_vs_production=ref, python_fallback=py,
                near_aligned_worst=float(M.near_aligned_gradient_errors().max()))


def b_g4():
    closed = {f"{int(a / 1e3)}km": M.closed_form_errors(a) for a in M.ALTITUDES_AB}
    errors = M.accuracy_errors()
    return dict(closed_forms=closed,
                adaptive=[dict(altitude_km=a / 1e3, sun_nadir_deg=b, rel_error=e) for a, b, e in errors],
                adaptive_worst=max(e for _, _, e in errors))


def b_g5():
    worst, worst_py = M.c6_parity(M.make_samples())
    return dict(production_vs_c6=worst, python_fallback_vs_production=worst_py)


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
    g3, g4, g5 = result["B_G3"], result["B_G4"], result["B_G5"]
    closed_ok = all(e["night"] <= t["b_g4_closed"] and e["subsolar_radial"] <= t["b_g4_closed"]
                    and e["subsolar_transverse"] <= t["b_g4_transverse"]
                    and e["night_reference"] <= t["b_g4_closed"] and e["subsolar_reference"] <= t["b_g4_closed"]
                    for e in g4["closed_forms"].values())
    l_g6 = {name: ("PASS" if max(c["position_vs_6_state_m"].values()) <= t["l_g6_pos"]
                   and max(c["phi_vs_48_relative"].values()) <= t["l_g6_phi"]
                   and c["lrp_effect_6h_m"] > t["l_g6_effect"] else "FAIL")
            for name, c in result["L_G6_informational"].items()}
    return {
        "B_G1": "PASS" if result["B_G1"]["production_worst"] <= t["b_g1"] else "FAIL",
        "B_G2": "PASS" if result["B_G2"]["production_worst"] <= t["b_g2"] else "FAIL",
        "B_G3": "PASS" if (g3["complex_step"] <= t["b_g3_cs"] and g3["reference_vs_production"] <= t["b_g3_ref"]
                           and g3["python_fallback"] <= t["b_g3_py"]
                           and g3["near_aligned_worst"] <= t["b_g3_near"]) else "FAIL",
        "B_G4": "PASS" if closed_ok and g4["adaptive_worst"] <= t["b_g4_grid"] else "FAIL",
        "B_G5": "PASS" if (g5["production_vs_c6"] <= t["b_g5"]
                           and g5["python_fallback_vs_production"] <= t["b_g5_py"]) else "FAIL",
        "L_G6_informational_cases": l_g6,
    }


def main(path):
    import numba
    import scipy
    result = dict(predeclaration="studies/phase17/configs/wp3_2_s2b_lunar_radiation_basis_predeclaration.json "
                                 "(b434013)",
                  commit=_git("rev-parse", "HEAD"), src_status=_git("status", "--porcelain", "--", "src"),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  numba=numba.__version__, kernel_compiled=hasattr(lr._kernel, "py_func"))
    for name, fn in (("B_G1", b_g1), ("B_G2", b_g2), ("B_G3", b_g3), ("B_G4", b_g4), ("B_G5", b_g5),
                     ("L_G6_informational", l_g6)):
        t0 = time.perf_counter()
        result[name] = fn()
        print(name, json.dumps(result[name])[:600], f"({time.perf_counter() - t0:.1f} s)", flush=True)
    result["thresholds"] = THRESHOLDS
    result["verdicts"] = verdicts(result)
    print(json.dumps(result["verdicts"]))
    Path(path).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
