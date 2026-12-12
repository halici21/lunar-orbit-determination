"""F3 WP3.2 S2-C, exploratory (written after the C_G4 FAIL): is the remaining error azimuthal or radial (rings)?

For the dense samples where production (60 x 144) misses 3e-4 most, the error against the adaptive cap integral
for several (n_theta, n_phi) rules in the same Sun-aligned basis.

usage: python wp3_2_s2c_diagnostic.py RESULTS_S2C.json OUT.json
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
for extra in (ROOT, ROOT / "studies" / "phase17" / "scripts"):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

import lunar_od.lunar_radiation as lr  # noqa: E402
from lunar_od.lunar_radiation import LunarRadiationOptions  # noqa: E402
from tests import test_wp3_2_lunar_radiation as M  # noqa: E402

RULES = ((60, 72), (60, 144), (60, 288), (60, 576), (120, 144), (120, 288), (240, 576))


def main(gates_path, out_path):
    dense = json.loads(Path(gates_path).read_text(encoding="utf-8"))["C_G4"]["dense_production_all"]
    worst = sorted(range(len(dense)), key=lambda k: -dense[k])[:8]
    r, s = M.make_samples()
    rows = []
    for i in worst:
        ref = M._adaptive_reference(r[i], s[i])
        z, s_hat = r[i] / np.linalg.norm(r[i]), s[i] / np.linalg.norm(s[i])
        errors = {}
        for n_theta, n_phi in RULES:
            got = lr.lunar_radiation_acceleration_per_k(r[i], s[i], LunarRadiationOptions(n_theta=n_theta, n_phi=n_phi))
            errors[f"{n_theta}x{n_phi}"] = float(np.linalg.norm(got - ref) / np.linalg.norm(ref))
        rows.append(dict(sample=i, altitude_km=float((np.linalg.norm(r[i]) - M.R_MOON_M) / 1e3),
                         sun_nadir_deg=float(np.degrees(np.arccos(z @ s_hat))), errors=errors))
        print(i, json.dumps(rows[-1]), flush=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    Path(out_path).write_text(json.dumps(dict(status="exploratory, after the C_G4 result", commit=commit, rows=rows),
                                         indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
