"""WP7.1 diagnostic: where WP2.7 G3's recorded hash diverges (SPICE-built arc vs the azimuth/elevation step).

Prints sha256 of each stage of tests/test_wp2_7_visibility.py::test_g3_realistic_elevation_change: the arc
(time, state, ITRF93 transform, Earth position), the visibility mask, the station vectors, and the old-body
elevations. Analysis only; it imports the test module's own helpers and changes no gate.
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()[:16]


def main() -> None:
    import tests.test_wp2_7_visibility as V
    from lunar_od.visibility import analyze_visibility_gap_with_transforms

    a = V.build_arc()
    print("t", sha(a["t"]))
    print("x", sha(a["x"]))
    print("xf", sha(a["xf"]))
    print("earth", sha(a["earth"](a["t"])))
    mask = analyze_visibility_gap_with_transforms(a["t"], a["x"], a["stations"], a["earth"], a["xf"], 1200.0,
                                                  a["config"])[2]
    print("mask", hashlib.sha256(np.asarray(mask).tobytes()).hexdigest()[:16])
    rho = V.visible_rho_ecef(a, mask)
    for st in a["stations"]:
        old = np.array([V.old_python_azel(v, st.lat_rad, st.lon_rad) for v in rho[st.name]])
        print(st.name, "rho", sha(rho[st.name]), "el", V.sha(old[:, 1])[:16])


if __name__ == "__main__":
    main()
