"""WP4.11 core: stressors, consistency labels, scores and decision rules.

Predeclaration: ``studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.json``.
Pure linear algebra and statistics. No SPICE, no file access, no production change.
Units: m, m/s, s, rad; NEES and the scores are dimensionless unless a docstring says otherwise.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy import stats

from wp4_10_handoff_core import scaled_cholesky

__all__ = [
    "add_outliers", "consistency", "decide", "energy_score", "expected_nees", "gap_mask", "gauss_markov",
    "is_covariance", "log_score", "longest_pass", "noncredibility", "per_bound_error", "summarise_position",
]

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]
DOF = 6


# --- stressors -------------------------------------------------------------------------------

def gauss_markov(white: FloatArray, t_s: FloatArray, station: NDArray[np.int64], tau_s: float) -> FloatArray:
    """Unit-variance Gauss-Markov noise per station and column, driven by ``white`` (n, channels).

    z_k = f z_(k-1) + sqrt(1 - f^2) w_k with f = exp(-dt / tau), so corr = exp(-|dt| / tau).
    """
    out = np.array(white, float)
    for s in np.unique(station):
        rows = np.flatnonzero(station == s)
        rows = rows[np.argsort(t_s[rows], kind="stable")]
        for previous, row in zip(rows[:-1], rows[1:]):
            f = float(np.exp(-(t_s[row] - t_s[previous]) / tau_s))
            out[row] = f * out[previous] + np.sqrt(1.0 - f * f) * white[row]
    return out


def add_outliers(white: FloatArray, rng: np.random.Generator, probability: float, size_sigma: float) -> FloatArray:
    """``white`` plus, with the given probability per scalar, an error of +-``size_sigma``."""
    hit = rng.random(white.shape) < probability
    sign = np.where(rng.random(white.shape) < 0.5, -1.0, 1.0)
    return np.asarray(white + hit * sign * size_sigma)


def gap_mask(t_s: FloatArray, fraction: tuple[float, float]) -> BoolArray:
    """Observations kept when the open part (f0, f1) of the observed span is removed."""
    u = (t_s - t_s.min()) / (t_s.max() - t_s.min())
    return np.asarray((u <= fraction[0]) | (u >= fraction[1]))


def longest_pass(t_s: FloatArray, station: NDArray[np.int64], step_s: float) -> NDArray[np.int64]:
    """Time-ordered rows of the longest run of one station without a missing sample."""
    best = np.zeros(0, dtype=np.int64)
    for s in np.unique(station):
        rows = np.flatnonzero(station == s)
        rows = rows[np.argsort(t_s[rows], kind="stable")]
        for run in np.split(rows, np.flatnonzero(np.diff(t_s[rows]) > 1.5 * step_s) + 1):
            if run.size > best.size:
                best = run
    return best


# --- one estimate ----------------------------------------------------------------------------

def is_covariance(p: FloatArray) -> bool:
    """Finite and positive definite after scaling to unit diagonal (independent of the units)."""
    if not np.all(np.isfinite(p)):
        return False
    try:
        scaled_cholesky(p)
    except np.linalg.LinAlgError:
        return False
    return True


def expected_nees(design: FloatArray, prior_information: FloatArray, noise_correlation: FloatArray) -> float:
    """Mean NEES of a linear MAP fit that takes correlated whitened noise for white.

    P^-1 = H'H + J0 and M = H'CH + J0 with H the whitened design and C the correlation of the
    whitened noise; the error covariance is P M P, so E[e' P^-1 e] = trace(P M).
    """
    information = design.T @ design + prior_information
    actual = design.T @ noise_correlation @ design + prior_information
    d = 1.0 / np.sqrt(np.diag(information))
    scale = np.outer(d, d)
    return float(np.trace(np.linalg.solve(information * scale, actual * scale)))


def log_score(nees: float, covariance: FloatArray) -> float:
    """Negative log density of the truth under the estimate (nats; key ``gneiting2007``)."""
    logdet = 2.0 * float(np.sum(np.log(np.diag(scaled_cholesky(covariance)))))
    return 0.5 * (nees + logdet + covariance.shape[0] * float(np.log(2.0 * np.pi)))


def energy_score(error: FloatArray, covariance: FloatArray, normal: FloatArray) -> float:
    """Energy score E|X - y| - E|X - X'|/2 of a Gaussian estimate, in the units of ``error``.

    Monte Carlo with the fixed draws ``normal`` (2 m, dim); lower is better (key ``gneiting2007``).
    """
    x = normal @ scaled_cholesky(covariance).T
    first, second = np.split(x, 2)
    spread = float(np.mean(np.linalg.norm(first - second, axis=1)))
    return float(np.mean(np.linalg.norm(x - error, axis=1))) - 0.5 * spread


# --- one cell --------------------------------------------------------------------------------

def per_bound_error(limits: Mapping[str, Any], pairs: int) -> float:
    return float(limits["family_error"]) / pairs


def consistency(nees: FloatArray, ok: BoolArray, limits: Mapping[str, Any], error: float) -> dict[str, Any]:
    """Label of one estimator in one cell; the first rule that applies wins."""
    trials, failed = int(ok.size), int(np.sum(~ok))
    used = np.asarray(nees, float)[ok]
    out: dict[str, Any] = {"trials": trials, "failed": failed}
    n = used.size
    if n >= 2:
        r = used / DOF
        mean, se = float(r.mean()), float(r.std(ddof=1) / np.sqrt(n))
        t = float(stats.t.isf(error, n - 1))
        count = int(np.sum(used > stats.chi2.ppf(0.95, DOF)))
        lower = float(stats.beta.ppf(error, count, n - count + 1)) if count else 0.0
        out.update(r_mean=mean, r_standard_error=se, r_bounds=[mean - t * se, mean + t * se], r_median=float(np.median(r)),
                   exceedance=count / n, exceedance_lower=lower)
    if failed > limits["failed_run_fraction_max"] * trials or n < 2:
        out["label"] = "NOT_ROBUST"
        return out
    low, high = out["r_bounds"]
    if low > limits["r_high"] or lower > limits["exceedance_limit"]:
        out["label"] = "OPTIMISTIC"
    elif high < limits["r_low"]:
        out["label"] = "PESSIMISTIC"
    elif low >= limits["r_low"] and high <= limits["r_high"]:
        out["label"] = "CONSISTENT"
    else:
        out["label"] = "UNRESOLVED"
    return out


def noncredibility(errors: FloatArray, covariances: FloatArray) -> dict[str, float]:
    """Noncredibility index and inclination indicator (dB; keys ``li2006``, ``li2012``).

    rho_i = e_i' P_i^-1 e_i / e_i' S^-1 e_i with S the sample mean-square error matrix;
    NCI = 10 mean|log10 rho|, inclination = 10 mean(log10 rho); positive means optimistic.
    Not a number when S is singular, that is with no more trials than states.
    """
    if len(errors) <= errors.shape[1]:
        return {"nci_db": float("nan"), "inclination_db": float("nan")}
    scale = np.sqrt(np.mean(errors**2, axis=0))
    e = errors / scale
    s = e.T @ e / len(e)
    claimed = np.array([x @ np.linalg.solve(p / np.outer(scale, scale), x) for x, p in zip(e, covariances)])
    actual = np.array([x @ np.linalg.solve(s, x) for x in e])
    ratio = 10.0 * np.log10(claimed / actual)
    return {"nci_db": float(np.mean(np.abs(ratio))), "inclination_db": float(np.mean(ratio))}


def summarise_position(position: FloatArray, reference: FloatArray, *, seed: int, resamples: int = 10000) -> dict[str, Any]:
    """Position-error quantiles (m) and the paired geometric-mean ratio to the reference."""
    logs = np.log(position) - np.log(reference)
    means = logs[np.random.default_rng(seed).integers(0, logs.size, (resamples, logs.size))].mean(axis=1)
    low, high = np.quantile(means, [0.025, 0.975])
    return {"median_m": float(np.median(position)), "p95_m": float(np.quantile(position, 0.95)),
            "max_m": float(position.max()), "rms_m": float(np.sqrt(np.mean(position**2))),
            "ratio_to_ref": float(np.exp(logs.mean())), "ratio_ci95": [float(np.exp(low)), float(np.exp(high))]}


# --- the study -------------------------------------------------------------------------------

def decide(labels: Mapping[tuple[str, str], str]) -> dict[str, str]:
    """Decision rules D1 to D5. ``labels`` maps (estimator, cell) to a label or to ``INVALID``."""
    def all_are(name: str, cells: tuple[str, ...], label: str = "CONSISTENT") -> bool:
        return all(labels[name, c] == label for c in cells)

    dmc = [labels["SRUKF_DMC", c] for c in ("C0", "C11", "C12")]
    not_consistent = sum(x not in ("CONSISTENT", "INVALID") for x in dmc)
    rules = {
        "D1_large_prior_work": (
            any(labels["SRUKF", c] == "OPTIMISTIC" for c in ("C1", "C2", "C14")),
            all_are("SRUKF", ("C1", "C2", "C3", "C5", "C14"))),
        "D2_coloured_noise_work": (
            all(labels[e, "C9"] == "OPTIMISTIC" for e in ("SRUKF", "EKF")),
            all(labels[e, "C9"] == "CONSISTENT" for e in ("SRUKF", "EKF"))),
        "D3_physical_Q_or_adaptive_DMC": (not_consistent >= 2, all_are("SRUKF_DMC", ("C0", "C11", "C12"))),
        "D4_robust_default_study": (
            all_are("SRUKF_ROBUST", ("C0", "C10")) and labels["SRUKF", "C10"] == "OPTIMISTIC",
            labels["SRUKF_ROBUST", "C0"] not in ("CONSISTENT", "INVALID")),
        "D5_bls_damping_default_study": (
            labels["BLS_LM", "C2"] == "NOT_ROBUST" and labels["BLS_LM_NIELSEN", "C2"] == "CONSISTENT",
            labels["BLS_LM", "C2"] == "CONSISTENT"),
    }
    return {name: "supported" if yes else "dropped" if no else "undecided" for name, (yes, no) in rules.items()}
