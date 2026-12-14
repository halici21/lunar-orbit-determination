"""WP4.10 core: covariance handoff between arcs without the eigenvalue floor.

Pure linear algebra and gate arithmetic for the study in
``wp4_10_formal_handoff.py``. No SPICE, no file access, no production change.

State order is (position, velocity) in m and m/s; covariances are in those units
squared. Epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

__all__ = [
    "accuracy_ratio_upper",
    "anees_interval",
    "equilibrated_sqrt_information",
    "evaluate_candidate",
    "floor_ratio",
    "nees",
    "orbit_frame_coordinates",
    "orbit_frame_jacobian",
    "orbit_frame_nees",
    "prior_cost_difference",
    "relinearised_prior",
    "scaled_cholesky",
    "select_candidate",
]

FloatArray = NDArray[np.float64]


def scaled_cholesky(covariance: FloatArray) -> FloatArray:
    """Factor S with ``S S^T = P``, computed from the unit-diagonal (correlation) matrix.

    Raises ``numpy.linalg.LinAlgError`` when P is not positive definite: no floor.
    """
    p = np.asarray(covariance, dtype=float)
    p = 0.5 * (p + p.T)
    sigma = np.sqrt(np.diag(p))
    if not np.all(np.isfinite(sigma)) or np.any(sigma <= 0.0):
        raise np.linalg.LinAlgError("covariance must have a finite positive diagonal")
    return np.asarray(sigma[:, None] * np.linalg.cholesky(p / sigma[:, None] / sigma[None, :]))


def equilibrated_sqrt_information(covariance: FloatArray) -> FloatArray:
    """Upper-triangular R with ``R^T R = P^-1``, independent of the units of the state."""
    factor = scaled_cholesky(covariance)
    sigma = np.sqrt(np.diag(np.asarray(covariance, dtype=float)))
    inverse = np.linalg.solve(factor / sigma[:, None], np.diag(1.0 / sigma))
    r = np.asarray(np.linalg.qr(inverse, mode="r"))
    return np.where(np.diag(r) < 0.0, -1.0, 1.0)[:, None] * r


def _orbit_triad(state: FloatArray) -> FloatArray:
    """Columns radial, transverse, normal of the instantaneous Moon-centred orbit frame."""
    radial = state[:3] / np.linalg.norm(state[:3])
    normal = np.cross(state[:3], state[3:])
    normal = normal / np.linalg.norm(normal)
    return np.column_stack([radial, np.cross(normal, radial), normal])


def orbit_frame_coordinates(state: FloatArray, reference: FloatArray) -> FloatArray:
    """Local coordinates of ``state`` about ``reference``: zero at the reference.

    Entries 0..2 are the rotation vector (rad, inertial axes) that takes the orbit
    frame of the reference to that of the state; entries 3..5 are the differences of
    radius (m), radial speed and transverse speed (m/s). A rotation of the whole
    orbit about any fixed axis is a straight line here. It is a curve in Cartesian
    components, and it is the weakly observed direction of a short tracking arc.
    """
    triad, triad0 = _orbit_triad(state), _orbit_triad(reference)

    def in_plane(x: FloatArray, t: FloatArray) -> FloatArray:
        return np.array([np.linalg.norm(x[:3]), x[3:] @ t[:, 0], x[3:] @ t[:, 1]])

    rotation = Rotation.from_matrix(triad @ triad0.T).as_rotvec()
    return np.concatenate([rotation, in_plane(state, triad) - in_plane(reference, triad0)])


def orbit_frame_jacobian(state: FloatArray, reference: FloatArray) -> FloatArray:
    """d(orbit_frame_coordinates)/d(state) at ``state`` by central differences.

    Steps 10 m and 1e-2 m/s: about 6e-6 of a low lunar orbit state, so truncation
    (step^2) and round-off (eps/step) are both near 1e-11 relative.
    """
    columns = []
    for step in np.diag([10.0] * 3 + [1e-2] * 3):
        difference = orbit_frame_coordinates(state + step, reference) - orbit_frame_coordinates(state - step, reference)
        columns.append(difference / (2.0 * step.max()))
    return np.column_stack(columns)


def orbit_frame_nees(estimate: FloatArray, truth: FloatArray, covariance: FloatArray) -> float:
    """NEES of a Cartesian estimate, with the error and covariance in orbit-frame coordinates."""
    g = orbit_frame_jacobian(estimate, estimate)
    return nees(orbit_frame_coordinates(truth, estimate), g @ covariance @ g.T)


def relinearised_prior(
    point: FloatArray, prior_mean: FloatArray, prior_sqrt_information: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """Cartesian prior (mean, R) equal, to first order at ``point``, to the orbit-frame prior.

    The orbit-frame prior cost is ``|R0 G0^-1 phi(x)|^2`` with phi about ``prior_mean``,
    G0 = dphi/dx there and R0 the Cartesian square-root information at ``prior_mean``.
    """
    g0 = orbit_frame_jacobian(prior_mean, prior_mean)
    g = orbit_frame_jacobian(point, prior_mean)
    mean = point - np.linalg.solve(g, orbit_frame_coordinates(point, prior_mean))
    r = np.asarray(np.linalg.qr(prior_sqrt_information @ np.linalg.solve(g0, g), mode="r"))
    return mean, np.where(np.diag(r) < 0.0, -1.0, 1.0)[:, None] * r


def prior_cost_difference(r_reference: FloatArray, r: FloatArray) -> float:
    """Largest relative difference of the prior costs ``|R x|^2`` over all directions x."""
    ratio = np.linalg.svd(np.linalg.solve(r_reference.T, r.T), compute_uv=False)
    return float(np.max(np.abs(ratio**2 - 1.0)))


def floor_ratio(covariance: FloatArray) -> float:
    """Smallest eigenvalue divided by the production floor; below 1 the floor is active."""
    vals = np.linalg.eigvalsh(0.5 * (covariance + covariance.T))
    return float(vals[0] / max(float(np.max(np.abs(vals))) * 1e-14, np.finfo(float).eps))


def nees(error: FloatArray, covariance: FloatArray) -> float:
    """``e^T P^-1 e`` evaluated in sigma units."""
    sigma = np.sqrt(np.diag(covariance))
    u = error / sigma
    return float(u @ np.linalg.solve(covariance / sigma[:, None] / sigma[None, :], u))


def anees_interval(trials: int, dof: int, probability: float) -> tuple[float, float]:
    """Two-sided chi-square interval of the trial-mean NEES divided by ``dof``."""
    tail = 0.5 * (1.0 - probability)
    total = trials * dof
    return float(chi2.ppf(tail, total) / total), float(chi2.ppf(1.0 - tail, total) / total)


def accuracy_ratio_upper(
    candidate_rms: FloatArray, reference_rms: FloatArray, *, seed: int, resamples: int, confidence: float
) -> tuple[float, float]:
    """Geometric-mean ratio candidate/reference over paired trials and its upper bootstrap bound."""
    logs = np.log(np.asarray(candidate_rms, float)) - np.log(np.asarray(reference_rms, float))
    rng = np.random.default_rng(seed)
    means = logs[rng.integers(0, logs.size, size=(resamples, logs.size))].mean(axis=1)
    return float(np.exp(logs.mean())), float(np.exp(np.quantile(means, confidence)))


def evaluate_candidate(
    nees_by_trial: FloatArray,
    rms: Mapping[str, FloatArray],
    candidate: str,
    converged_fraction: float,
    unit_error: float,
    thresholds: Mapping[str, Any],
) -> dict[str, Any]:
    """Gates G1-G5 of one candidate in one scenario.

    ``nees_by_trial`` is (trials, handoff arcs), already divided by 6; ``rms`` maps a
    variant name to its per-trial RMS position error over the handoff arcs (m).
    """
    per_arc = nees_by_trial.mean(axis=0)
    boot = dict(seed=int(thresholds["bootstrap_seed"]), resamples=int(thresholds["bootstrap_resamples"]),
                confidence=float(thresholds["bootstrap_confidence"]))
    floor, floor_up = accuracy_ratio_upper(rms[candidate], rms["A_FLOOR_Q0"], **boot)
    hot, hot_up = accuracy_ratio_upper(rms[candidate], rms["H_HOT"], **boot)
    limit = float(thresholds["accuracy_ratio_upper_max"])
    gates = {
        "G1_not_overconfident": bool(per_arc.max() <= thresholds["anees_over_6_per_arc_max"]),
        "G2_not_overconservative": bool(per_arc.mean() >= thresholds["anees_over_6_mean_min"]),
        "G3_accuracy": bool(floor_up <= limit and hot_up <= limit),
        "G4_unit_invariance": bool(unit_error <= thresholds["unit_invariance_max"]),
        "G5_convergence": bool(converged_fraction >= thresholds["converged_fraction_min"]),
    }
    return {
        "anees_over_6_per_arc": per_arc.tolist(), "anees_over_6_mean": float(per_arc.mean()),
        "ratio_vs_floor": [floor, floor_up], "ratio_vs_hot": [hot, hot_up],
        "unit_error": unit_error, "converged_fraction": converged_fraction,
        "gates": gates, "pass": all(gates.values()),
    }


def select_candidate(results: Mapping[str, Mapping[str, Mapping[str, Any]]], preference: list[str]) -> str:
    """First candidate, in the predeclared order, that passes every gate in every scenario."""
    for name in preference:
        if all(scenario[name]["pass"] for scenario in results.values()):
            return f"QUALIFIED_{name}"
    return "NONE_QUALIFIED"
