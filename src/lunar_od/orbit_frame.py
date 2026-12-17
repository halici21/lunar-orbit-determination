"""Orbit-frame coordinates of a Moon-centred state about a reference state.

Coordinates xi (6): entries 0..2 are the rotation vector (rad, inertial axes) that takes
the radial-transverse-normal frame of the reference to that of the state; entries 3..5 are
the differences of radius (m), radial speed and transverse speed (m/s). xi = 0 at the
reference. A rotation of the whole orbit about a fixed axis is a straight line here and a
curve in Cartesian components; it is the weakly observed direction of a short tracking arc
(study WP4.10-R, ``studies/phase17/reports/wp4_10r_formal_handoff.md``).

States are (position, velocity) in m and m/s. Rectilinear states have no orbit frame.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.spatial.transform import Rotation

from lunar_od._scimeta import scientific_method, source

__all__ = ["orbit_frame_coordinates", "orbit_frame_state", "orbit_frame_state_jacobian"]

FloatArray = NDArray[np.float64]

#: Below this rotation angle [rad] the left Jacobian uses its series; the next term is
#: angle^2/24 < 5e-10 of the one kept.
SERIES_ANGLE_RAD = 1e-4


def _orbit_triad(state: FloatArray) -> FloatArray:
    """Columns radial, transverse, normal of the instantaneous orbit frame."""
    radial = state[:3] / np.linalg.norm(state[:3])
    normal = np.cross(state[:3], state[3:])
    normal = normal / np.linalg.norm(normal)
    return np.column_stack([radial, np.cross(normal, radial), normal])


def _in_plane(state: FloatArray, triad: FloatArray) -> FloatArray:
    return np.array([np.linalg.norm(state[:3]), state[3:] @ triad[:, 0], state[3:] @ triad[:, 1]])


def orbit_frame_coordinates(state: FloatArray, reference: FloatArray) -> FloatArray:
    """Coordinates xi of ``state`` about ``reference``."""
    triad, triad0 = _orbit_triad(state), _orbit_triad(reference)
    rotation = Rotation.from_matrix(triad @ triad0.T).as_rotvec()
    return np.concatenate([rotation, _in_plane(state, triad) - _in_plane(reference, triad0)])


def orbit_frame_state(xi: FloatArray, reference: FloatArray) -> FloatArray:
    """The state at coordinates ``xi`` about ``reference``; inverse of the function above."""
    triad0 = _orbit_triad(reference)
    triad = Rotation.from_rotvec(xi[:3]).as_matrix() @ triad0
    radius, radial_speed, transverse_speed = _in_plane(reference, triad0) + xi[3:]
    return np.concatenate([radius * triad[:, 0], radial_speed * triad[:, 0] + transverse_speed * triad[:, 1]])


def _skew(v: FloatArray) -> FloatArray:
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


@scientific_method("lunar_od.orbit_frame.state_jacobian", operation="orbit.coordinates.state_jacobian")
@source("REF-SOLA-2018", where="eq. (145)", review="equation_read",
        note="the left Jacobian of SO(3) only; the orbit-frame coordinates are defined in this module")
def orbit_frame_state_jacobian(xi: FloatArray, reference: FloatArray) -> FloatArray:
    """d(orbit_frame_state)/d(xi), closed form.

    A change of the rotation vector turns the state by ``J_l(xi) d(xi)`` with J_l the left
    Jacobian of SO(3) (Sola, Deray and Atchuthan 2018, eq. 145; key ``sola_2018``).
    """
    state, k = orbit_frame_state(xi, reference), _skew(xi[:3])
    angle = float(np.linalg.norm(xi[:3]))
    if angle < SERIES_ANGLE_RAD:
        a, b = 0.5, 1.0 / 6.0
    else:
        a, b = (1.0 - np.cos(angle)) / angle**2, (angle - np.sin(angle)) / angle**3
    left = np.eye(3) + a * k + b * k @ k
    triad = _orbit_triad(state)
    out = np.zeros((6, 6))
    out[:3, :3], out[3:, :3] = -_skew(state[:3]) @ left, -_skew(state[3:]) @ left
    out[:3, 3], out[3:, 4:] = triad[:, 0], triad[:, :2]
    return out
