"""F3 WP3.1-R survey driver: its base closure is production's own 6-state RHS (interface contract).

``wp3_1_materiality_survey.closure`` calls the private ``dynamics._build_state_rhs`` directly. When that
signature gained ``j2_rotation_at`` / ``j2_radius_m`` (F1 X-02) the positional call stopped binding and the
driver raised TypeError before any cell ran. These tests run the driver's own base propagation (both
profiles, P0 and D2) and require it to reproduce ``dynamics.propagate_state`` with the same settings, so any
later signature or wiring drift fails here. Synthetic geometry, no SPICE kernels.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "studies" / "phase17" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import wp3_1_materiality_survey as S  # noqa: E402
from lunar_od.constants import R_MOON_M  # noqa: E402
from lunar_od.ephemeris_generation import gravitational_parameters  # noqa: E402
from lunar_od.srp import SRPOptions  # noqa: E402

#: 2 h at 60 s: more than one 100 km lunar orbit (period ~1.97 h), so the arc crosses the lunar shadow.
T_SHORT = np.arange(0.0, 7200.0 + 30.0, 60.0)
K_SRP_M2_PER_KG = 0.010
EARTH_MCI_M = np.array([0.0, 384400e3, 0.0])
SUN_MCI_M = np.array([149.6e9, 0.0, 0.0])


class _FixedEphemeris:
    """Fixed Moon-centred Earth and Sun positions (m); enough geometry for a contract test."""

    def earth_position(self, t_s: float) -> np.ndarray:
        return EARTH_MCI_M.copy()

    def sun_position(self, t_s: float) -> np.ndarray:
        return SUN_MCI_M.copy()


def _cell() -> S.Cell:
    mus = gravitational_parameters("DE440")
    r0 = R_MOON_M + S.ALTITUDE_M
    v0 = float(np.sqrt(mus[0] / r0))
    x0 = np.array([r0, 0.0, 0.0, 0.0, v0, 0.0])            # equatorial orbit in the Sun plane: it eclipses
    return S.Cell("synthetic", "E0", 0.0, x0, _FixedEphemeris(), mus,
                  SRPOptions(k_srp_m2_per_kg=K_SRP_M2_PER_KG), {}, {})


def test_closure_builds_a_callable_rhs_and_sun_lookup():
    cell = _cell()
    rhs, sun = S.closure(cell)
    xdot = np.asarray(rhs(0.0, cell.x0), dtype=float)
    assert xdot.shape == (6,)
    np.testing.assert_array_equal(xdot[:3], cell.x0[3:])  # position rate is the velocity, exactly
    np.testing.assert_array_equal(np.asarray(sun(0.0), dtype=float), SUN_MCI_M)


@pytest.mark.parametrize("profile", S.PROFILES)
def test_base_run_reproduces_propagate_state(monkeypatch, profile):
    monkeypatch.setattr(S, "T_GRID", T_SHORT)
    monkeypatch.setattr(S, "PROFILE", profile)
    cell = _cell()
    states, count = S.run_base(cell)
    reference = S.production(cell, cell.x0, K_SRP_M2_PER_KG)
    if profile == "D2":
        assert count > 0                                   # the arc really crosses penumbra contacts
    # Same RHS, same integrator, same tolerances and grid: the trajectories are the same numbers.
    np.testing.assert_array_equal(states, reference)
