"""WP4.13 rules without the problem: mechanism tests, verdict and covariance comparison.

Predeclaration: ``studies/phase17/configs/wp4_13_srukf_long_arc_predeclaration.json``.
Inputs are NEES values (dimensionless) and covariances in m and m/s.

Sources:
    Wilcoxon signed-rank test: Wilcoxon (1945), Individual comparisons by ranking methods,
    Biometrics Bulletin 1(6), 80-83, doi:10.2307/3001968 (``wilcoxon1945`` in docs/references.bib);
    evaluated with ``scipy.stats.wilcoxon``.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import scipy.linalg
from numpy.typing import NDArray
from scipy import stats

__all__ = ["dose_test", "generalised_eigenvalues", "mechanism", "verdict"]

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]


def dose_test(larger: FloatArray, smaller: FloatArray, ok: BoolArray, level: float) -> dict[str, float | bool]:
    """One-sided Wilcoxon signed-rank test that log NEES of ``larger`` exceeds that of ``smaller``.

    Trials are paired; only trials where both runs succeeded (``ok``) are used.
    """
    difference = np.log(np.asarray(larger, float)[ok]) - np.log(np.asarray(smaller, float)[ok])
    if difference.size < 2:
        raise ValueError("the dose test needs at least two paired trials")
    p_value = float(stats.wilcoxon(difference, alternative="greater").pvalue)
    return {"pairs": int(difference.size), "median_log_ratio": float(np.median(difference)),
            "p_value": p_value, "pass": p_value <= level}


def mechanism(m1_label: str, dose: list[dict[str, float | bool]], r_stm: float, r_ekf: float,
              margin: float = 0.05) -> dict[str, object]:
    """M1 optimism at the comparison tolerance, M2 every dose step, M3 STM prediction equals the EKF."""
    parts = {"M1_problem": m1_label == "OPTIMISTIC",
             "M2_dose": all(bool(step["pass"]) for step in dose),
             "M3_linear_prediction": bool(abs(r_stm - r_ekf) <= margin)}
    failed = [k for k, v in parts.items() if not v]
    return {**parts, "verdict": "SUPPORTED" if not failed else "NOT_SUPPORTED", "failed_parts": failed}


def verdict(passes: Mapping[str, bool], setup_valid: bool) -> str:
    """Predeclared verdict from the two candidates; an invalid setup decides first."""
    if not setup_valid:
        return "INVALID_SETUP"
    stm, t13 = passes["SRUKF_STM"], passes["SRUKF_T13"]
    if stm and t13:
        return "QUALIFIED_BOTH"
    return "QUALIFIED_STM" if stm else "QUALIFIED_T13" if t13 else "NOT_QUALIFIED"


def generalised_eigenvalues(covariance: FloatArray, reference: FloatArray) -> FloatArray:
    """Eigenvalues of ``covariance`` relative to ``reference`` (ascending), after Jacobi scaling.

    A value below 1 is a direction in which ``covariance`` claims more certainty than ``reference``.
    The values do not depend on the units of the state.
    """
    scale = np.sqrt(np.diag(reference))
    a = covariance / np.outer(scale, scale)
    b = reference / np.outer(scale, scale)
    return np.asarray(scipy.linalg.eigh(0.5 * (a + a.T), 0.5 * (b + b.T), eigvals_only=True), float)
