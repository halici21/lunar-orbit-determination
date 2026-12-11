"""``lunar_od.orbit_frame``: coordinates, inverse map and Jacobian (WP4.10-I). Oracles: the inverse
pair, rigid rotations and central differences. No SPICE."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from lunar_od.orbit_frame import orbit_frame_coordinates, orbit_frame_state, orbit_frame_state_jacobian

LLO = np.array([1.2e6, -1.1e6, 0.8e6, 700.0, 1100.0, 450.0])      # low lunar orbit, m and m/s
XI = np.array([2e-2, -1e-2, 3e-2, 250.0, 0.4, -0.3])              # rad, m, m/s


@pytest.mark.parametrize("scale", [0.0, 1e-4, 1.0])
def test_state_map_inverts_the_coordinates(scale):
    xi = orbit_frame_coordinates(orbit_frame_state(scale * XI, LLO), LLO)
    np.testing.assert_allclose(xi[:3], scale * XI[:3], rtol=0, atol=1e-14)    # rad, float64 round-off
    np.testing.assert_allclose(xi[3:], scale * XI[3:], rtol=0, atol=2e-9)     # m, eps * 2e6 m


def test_rotating_the_whole_orbit_changes_only_the_rotation_vector():
    rotation = Rotation.from_rotvec(XI[:3])
    xi = orbit_frame_coordinates(np.concatenate([rotation.apply(LLO[:3]), rotation.apply(LLO[3:])]), LLO)
    np.testing.assert_allclose(xi[:3], XI[:3], rtol=0, atol=1e-14)    # rad, float64 round-off
    np.testing.assert_allclose(xi[3:], 0.0, atol=2e-9)                # m, eps * 2e6 m


@pytest.mark.parametrize("scale", [0.0, 1e-4, 1.0])
def test_state_jacobian_matches_central_differences(scale):
    """scale 1e-4 uses the small-angle series, scale 1 the closed form."""
    jac = orbit_frame_state_jacobian(scale * XI, LLO)
    size = np.array([np.linalg.norm(LLO[:3])] * 3 + [np.linalg.norm(LLO[3:])] * 3)
    for i, h in enumerate([1e-5] * 3 + [10.0, 1e-2, 1e-2]):
        e = np.zeros(6)
        e[i] = h
        fd = (orbit_frame_state(scale * XI + e, LLO) - orbit_frame_state(scale * XI - e, LLO)) / (2 * h)
        # relative to the state: truncation h^2/6 = 2e-11, round-off eps/h = 2e-11
        np.testing.assert_allclose(jac[:, i] / size, fd / size, rtol=0, atol=1e-10)
