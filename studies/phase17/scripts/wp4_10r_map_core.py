"""WP4.10-R core: one MAP fit in orbit-frame coordinates, with step control.

WP4.10 linearised the orbit-frame prior outside the estimator; that loop entered a
two-point cycle. Here the unknowns are the orbit-frame coordinates xi of
``wp4_10_handoff_core.orbit_frame_coordinates`` themselves. The handed-over prior is
then exactly quadratic, ``|R xi|^2``, and only the measurement model is nonlinear.

Pure linear algebra. No SPICE, no file access, no production change.
Units: rad, m, m/s; states are position and velocity in m and m/s.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.spatial.transform import Rotation

from wp4_10_handoff_core import _orbit_triad

__all__ = ["MapFit", "map_fit", "orbit_frame_state", "orbit_frame_state_jacobian"]

FloatArray = NDArray[np.float64]
LAMBDA_FIRST, LAMBDA_FACTOR, LAMBDA_MAX = 1e-4, 10.0, 1e12


@dataclass(frozen=True)
class MapFit:
    """Solution, covariance in the fit coordinates, and how the iteration ended."""

    xi: FloatArray
    covariance: FloatArray
    cost: float
    converged: bool
    iterations: int
    rejected: int
    decrement: float


def orbit_frame_state(xi: FloatArray, reference: FloatArray) -> FloatArray:
    """Inverse of ``orbit_frame_coordinates``: the state at coordinates xi about the reference."""
    triad0 = _orbit_triad(reference)
    triad = Rotation.from_rotvec(xi[:3]).as_matrix() @ triad0
    radius = np.linalg.norm(reference[:3]) + xi[3]
    speeds = reference[3:] @ triad0[:, :2] + xi[4:]
    return np.concatenate([radius * triad[:, 0], triad[:, :2] @ speeds])


def _skew(v: FloatArray) -> FloatArray:
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def orbit_frame_state_jacobian(xi: FloatArray, reference: FloatArray) -> FloatArray:
    """d(orbit_frame_state)/d(xi), closed form.

    A change of the rotation vector turns the state by ``J_l(xi) d(xi)``, with J_l the
    left Jacobian of SO(3) (Sola, Deray and Atchuthan 2018, key ``sola_2018``).
    """
    state, k = orbit_frame_state(xi, reference), _skew(xi[:3])
    angle = float(np.linalg.norm(xi[:3]))
    if angle < 1e-4:          # series; the next term is angle^2/24 < 5e-10 of the second term
        a, b = 0.5, 1.0 / 6.0
    else:
        a, b = (1.0 - np.cos(angle)) / angle**2, (angle - np.sin(angle)) / angle**3
    left = np.eye(3) + a * k + b * k @ k
    triad = _orbit_triad(state)
    out = np.zeros((6, 6))
    out[:3, :3], out[3:, :3] = -_skew(state[:3]) @ left, -_skew(state[3:]) @ left
    out[:3, 3], out[3:, 4:] = triad[:, 0], triad[:, :2]
    return out


def map_fit(
    model: Callable[[FloatArray], tuple[FloatArray, FloatArray]],
    prior_sqrt_information: FloatArray,
    *,
    max_iter: int,
    tol_sigma: float,
    start: FloatArray | None = None,
) -> MapFit:
    """Minimise ``|e(xi)|^2 + |R xi|^2`` by Levenberg-Marquardt on a QR factor.

    The iteration starts at ``start``, by default at the prior mean xi = 0.

    ``model(xi)`` returns the whitened residual e = W^(1/2) (y - h) and the whitened design
    dh/dxi. A step is taken only when the cost falls. The fit has converged when the
    undamped step is at most ``tol_sigma`` in posterior standard deviations.
    """
    r, n = prior_sqrt_information, prior_sqrt_information.shape[1]

    def linearise(xi: FloatArray) -> tuple[FloatArray, FloatArray, float]:
        e, design = model(xi)
        b = np.concatenate([e, -r @ xi])
        return np.vstack([design, r]), b, float(b @ b)

    xi, damping, rejected = np.zeros(n) if start is None else np.array(start, float), 0.0, 0
    a, b, cost = linearise(xi)
    converged, decrement, iteration = False, np.inf, 0
    for iteration in range(1, max_iter + 1):
        size = np.linalg.norm(a, axis=0)
        full = np.linalg.lstsq(a / size, b, rcond=None)[0]
        decrement = float(np.linalg.norm(a / size @ full))
        if decrement <= tol_sigma:
            converged = True
            break
        rows = np.vstack([a / size, np.sqrt(damping) * np.eye(n)])
        step = np.linalg.lstsq(rows, np.concatenate([b, np.zeros(n)]), rcond=None)[0] / size
        trial = linearise(xi + step)
        if trial[2] < cost:
            xi, (a, b, cost) = xi + step, trial
            damping = damping / LAMBDA_FACTOR if damping > LAMBDA_FIRST else 0.0
        else:
            rejected += 1
            damping = max(LAMBDA_FIRST, damping * LAMBDA_FACTOR)
            if damping > LAMBDA_MAX:
                break
    size = np.linalg.norm(a, axis=0)
    inverse = np.linalg.inv(np.linalg.qr(a / size, mode="r")) / size[:, None]
    return MapFit(xi, inverse @ inverse.T, cost, converged, iteration, rejected, decrement)
