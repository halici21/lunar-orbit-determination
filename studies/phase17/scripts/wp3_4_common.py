"""F3 WP3.4: shared set-up of the LRO dynamic-hypothesis runs.

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json.

The dynamics variant is chosen by the environment variable ``WP34_VARIANT`` (``base``, ``tide``) and read at
import, so ProcessPoolExecutor workers, which re-import this module, run the same RHS as the main process.
``tide`` adds the production opt-in lunar solid tide (``lunar_od.lunar_tide``, WP3.2 S1) to F2's empirical
propagation RHS; ``base`` leaves F2's RHS untouched. Units: SI (m, m/s, s); times are TDB seconds from the
Problem's et0.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase_f2_lro_od as M  # noqa: E402
M.use_historical_numerics()  # F2p / F2r numerics: legacy 20 s grid, quantised station epochs
import phase_f2r_postfit_growth as R  # noqa: E402

__all__ = ["PRE", "PARTS", "VARIANT", "TIDE", "e2_solution", "write_part", "read_part", "f2r_parts", "rtn_rms"]

PRE = "studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json"
PARTS = HERE.parent / "results" / "wp3_4_parts"
VARIANT = os.environ.get("WP34_VARIANT", "base")
if VARIANT not in ("base", "tide"):
    raise ValueError(f"WP34_VARIANT must be base or tide, got {VARIANT!r}")


def _tide_options():
    from lunar_od.lunar_tide import LunarTideOptions
    return LunarTideOptions(static_field_convention="TIDE_FREE")


TIDE = _tide_options() if VARIANT == "tide" else None


def _propagate_empirical_wp34(self, t, x0, k, emp):
    """F2's ``Problem._propagate_empirical`` with the production tide passed to ``_build_state_rhs``.

    Identical to the F2 driver's method otherwise (same RHS builder, empirical term, shadow segmentation).
    The tide model is Petit & Luzum (2010), IERS Conventions 2010, eq. 6.6, as implemented and qualified in
    ``lunar_od.lunar_tide`` (WP3.2 S1 report).
    """
    from lunar_od import dynamics as dyn
    from lunar_od.srp import SRPOptions
    srp = SRPOptions(k_srp_m2_per_kg=k)
    rhs, get_sun = dyn._build_state_rhs(t, self.mu_m, self.mu_e, self.mu_s, self.eph.earth_position,
                                        self.eph.sun_position, 0.0, 0.0, "indirect", self.model, None,
                                        self.setup.et0, srp, *dyn.lunar_j2_orientation(0.0), lunar_tide=TIDE)
    e = np.asarray(emp, float)

    def rhs_e(tt, y):
        out = np.array(rhs(tt, y), dtype=float, copy=True)
        out[3:6] += M.empirical_acceleration(y, e)
        return out

    cuts = dyn._shadow_contact_times(rhs_e, t, x0, get_sun, srp, self.rtol, self.atol)
    return np.asarray(dyn._integrate_segmented(t, x0, rhs_e, self.rtol, self.atol, "DOP853", cuts,
                                               "WP3.4 tide propagation",
                                               contact_check=dyn._shadow_contact_check(get_sun, srp)))


_ORIGINAL_PROPAGATE = M.Problem._propagate_empirical   # F2's tide-free method (G_TIDE_SIZE reference)
if VARIANT == "tide":
    M.Problem._propagate_empirical = _propagate_empirical_wp34


def e2_solution() -> tuple[np.ndarray, float, np.ndarray]:
    """E2's x0 (m, m/s), K (m^2/kg) and empirical accelerations (m/s^2) from F2r's part file."""
    e2 = json.loads((R.PARTS / "E2.json").read_text(encoding="utf-8"))
    return np.array(e2["x0"]), float(e2["k_srp"]), np.array([e2["empirical_mps2"][n] for n in M.EMP_NAMES])


def f2r_parts() -> dict:
    return {n: json.loads((R.PARTS / f"{n}.json").read_text(encoding="utf-8")) for n in ("E0", "E2")}


def write_part(name: str, obj: dict) -> None:
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / f"{name}.json").write_text(json.dumps(obj, indent=1), encoding="utf-8")


def read_part(name: str) -> dict:
    return json.loads((PARTS / f"{name}.json").read_text(encoding="utf-8"))


def rtn_rms(t: np.ndarray, est: np.ndarray, ref: np.ndarray, lo: float, hi: float) -> list[float]:
    """RMS of est - ref position in ref's R/T/N over lo <= t <= hi (m)."""
    sel = (t >= lo) & (t <= hi)
    d = R.rtn(est[sel], ref[sel])[:, :3]
    return np.sqrt(np.mean(d ** 2, axis=0)).tolist()
