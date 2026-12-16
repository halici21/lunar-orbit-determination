"""F3 WP3.2 S2-B, exploratory (written after the B_G3 and B_G5 FAIL): where the two failures come from.

1. B_G5: for the L_G2 samples where the Sun-aligned rule and the C6 rule differ most, the error of each rule
   against the test's independent adaptive cap integral (which rule is wrong, and by how much).
2. B_G3: on the near-aligned cases, production gradient vs complex step against the angle to the Sun line
   (a rounding law, or a derivation error).

usage: python wp3_2_s2b_diagnostic.py OUT.json
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
for extra in (ROOT, ROOT / "studies" / "phase17" / "scripts"):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

import lunar_od.lunar_radiation as lr  # noqa: E402
import phase_c6_lunar_radiation as C6  # noqa: E402
from tests import test_wp3_2_lunar_radiation as M  # noqa: E402


def _rel(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def c6_distance(n_worst=12):
    r, s = M.make_samples()
    new = [lr.lunar_radiation_acceleration_per_k(r[i], s[i], M.LRP) for i in range(r.shape[0])]
    old = [C6.acceleration_kernel(r[i], s[i])[0] for i in range(r.shape[0])]
    d = np.array([_rel(a, b) for a, b in zip(new, old)])
    rows = []
    for i in np.argsort(d)[::-1][:n_worst]:
        ref = M._adaptive_reference(r[i], s[i])
        z, s_hat = r[i] / np.linalg.norm(r[i]), s[i] / np.linalg.norm(s[i])
        rows.append(dict(sample=int(i), altitude_km=float((np.linalg.norm(r[i]) - M.R_MOON_M) / 1e3),
                         sun_nadir_deg=math.degrees(math.acos(float(z @ s_hat))), new_vs_c6=float(d[i]),
                         new_vs_reference=_rel(new[i], ref), c6_vs_reference=_rel(old[i], ref)))
    return {"count_above_3e-4": int((d > 3e-4).sum()), "count_above_1e-4": int((d > 1e-4).sum()), "n": int(d.size),
            "worst": rows}


def near_line_gradient():
    rows = []
    for r, s in M.make_near_aligned_cases():
        z, s_hat = r / np.linalg.norm(r), s / np.linalg.norm(s)
        g = lr.lunar_radiation_gradient_per_k(r, s, M.LRP)
        rows.append(dict(angle_rad=math.acos(min(1.0, abs(float(z @ s_hat)))),
                         sunward=bool(z @ s_hat > 0.0), production_vs_complex_step=_rel(g, M._complex_step_jacobian(r, s))))
    return sorted(rows, key=lambda row: row["angle_rad"])


def main(path):
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    result = dict(status="exploratory, after the B_G3 and B_G5 results", commit=commit,
                  c6_distance=c6_distance(), near_line_gradient=near_line_gradient())
    Path(path).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(result)[:1500])


if __name__ == "__main__":
    main(sys.argv[1])
