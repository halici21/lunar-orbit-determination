"""EU M8: boundary behaviour of four guard functions (filters.py, estimators.py), recorded before any fix.

A guard must give the correct result or an explicit error. The cases where it does neither are the defects D1 to D6
of the EU M8 report; each is a strict xfail that asserts the wanted behaviour, so a fix turns it into an XPASS and the
test must then be changed. The oracle is numpy.linalg on the same problem at unit scale. Covariances in this project lie
far inside the safe range (factors 1e-6 to 1e6 in SI units); no reported result depends on D1 to D6.
"""
from __future__ import annotations

import logging
import math

import numpy as np
import pytest

from lunar_od.estimators import _equilibrated_condition
from lunar_od.filters import _cholupdate_lower, _ensure_psd, _refactorize_signed_covariance

RNG = np.random.default_rng(20261219)  # EU M8 predeclaration
A = RNG.standard_normal((4, 4))
P = A @ A.T + 4.0 * np.eye(4)
L = np.linalg.cholesky(P)
V = 0.5 * RNG.standard_normal(4)
UPDATED = np.linalg.cholesky(P + np.outer(V, V))
COND_P = float(np.linalg.cond(P / np.sqrt(np.outer(np.diag(P), np.diag(P)))))
RTOL = 1e-12  # a 4 x 4 rank-one update: round-off about 1e-15 relative (pilot 1.7e-16)


def _correct_or_explicit(call, reference, scale=1.0):
    """True when ``call`` raises a LinAlgError/ValueError, or returns ``scale * reference`` to RTOL."""
    with np.errstate(all="ignore"):
        try:
            out = call()
        except (np.linalg.LinAlgError, ValueError):
            return True
    return bool(np.all(np.isfinite(out)) and np.allclose(out / scale, reference, rtol=RTOL, atol=0.0))


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("scale", [1.0, 1e150, 1e-150])
def test_cholesky_update_is_correct_inside_the_safe_range(sign, scale):
    reference = np.linalg.cholesky(P + sign * np.outer(V, V))
    out = _cholupdate_lower(scale * L, scale * V, sign=sign)
    np.testing.assert_allclose(out / scale, reference, rtol=RTOL)
    np.testing.assert_allclose(_cholupdate_lower(L, 0.0 * V, sign=-1), L, rtol=0.0)


def test_cholesky_downdate_to_a_singular_matrix_raises():
    with pytest.raises(np.linalg.LinAlgError):
        _cholupdate_lower(np.eye(2), np.array([1.0, 0.0]), sign=-1)


_XFAIL = "EU M8 defect {}: {}; fix is a separate owner decision (filters.py / estimators.py)"


@pytest.mark.xfail(strict=True, reason=_XFAIL.format("D1", "squares overflow from scale 1e154"))
def test_d1_cholesky_update_at_large_scale():
    assert _correct_or_explicit(lambda: _cholupdate_lower(1e160 * L, 1e160 * V, sign=1), UPDATED, 1e160)


@pytest.mark.xfail(strict=True, reason=_XFAIL.format("D2", "subnormal squares below scale 1e-154"))
def test_d2_cholesky_update_at_small_scale():
    assert _correct_or_explicit(lambda: _cholupdate_lower(1e-160 * L, 1e-160 * V, sign=1), UPDATED, 1e-160)


@pytest.mark.xfail(strict=True, reason=_XFAIL.format("D3", "a positive-definite update is refused at scale 1e-170"))
def test_d3_cholesky_update_is_not_refused_at_small_scale():
    out = _cholupdate_lower(1e-170 * L, 1e-170 * V, sign=1)
    np.testing.assert_allclose(out / 1e-170, UPDATED, rtol=1e-6)


@pytest.mark.xfail(strict=True, reason=_XFAIL.format("D4", "division by a zero diagonal of the factor"))
def test_d4_cholesky_update_with_a_zero_diagonal():
    base, vector = np.diag([1.0, 0.0, 1.0]), np.array([0.1, 0.2, 0.3])
    reference = np.linalg.cholesky(base + np.outer(vector, vector))
    assert _correct_or_explicit(lambda: _cholupdate_lower(base, vector, sign=1), reference)


@pytest.mark.xfail(strict=True, reason=_XFAIL.format("D5", "non-finite input propagates without an error"))
@pytest.mark.parametrize("where", ["vector_nan", "vector_inf", "factor_nan"])
def test_d5_cholesky_update_refuses_non_finite_input(where):
    factor, vector = L.copy(), V.copy()
    if where == "factor_nan":
        factor[2, 2] = math.nan
    else:
        vector[0] = math.nan if where == "vector_nan" else math.inf
    with np.errstate(all="ignore"), pytest.raises((np.linalg.LinAlgError, ValueError)):
        _cholupdate_lower(factor, vector, sign=1)


@pytest.mark.parametrize("scale", [1.0, 1e150, 1e-150])
def test_ensure_psd_keeps_a_positive_definite_matrix(scale):
    np.testing.assert_allclose(_ensure_psd(scale * P, 1e-12) / scale, P, rtol=1e-15)


def test_ensure_psd_floors_in_the_equilibrated_matrix():
    singular = np.outer(V, V)
    floored = _ensure_psd(singular, 1e-12)
    # the floor is applied in the matrix equilibrated by the INPUT diagonal; re-equilibrating by the output
    # diagonal moves the smallest eigenvalue by about 1e-5 relative, so the check uses the input scaling
    d = np.sqrt(np.diag(singular))
    # the rebuilt matrix carries an absolute round-off of about n * eps * ||E||_2 (n = 4, ||E||_2 = 4): 3.5e-15
    assert np.min(np.linalg.eigvalsh(floored / np.outer(d, d))) >= 1e-12 - 4 * 4 * 2.2e-16 * 4
    # by design: a zero matrix has no units of its own and becomes the floor times the identity
    np.testing.assert_array_equal(_ensure_psd(np.zeros((3, 3)), 1e-12), 1e-12 * np.eye(3))


@pytest.mark.parametrize("value", [math.nan, math.inf])
def test_ensure_psd_refuses_non_finite_input(value):
    bad = P.copy()
    bad[1, 1] = value
    with pytest.raises(np.linalg.LinAlgError):
        _ensure_psd(bad, 1e-12)


def test_refactorization_is_correct_and_visible(caplog):
    np.testing.assert_allclose(_refactorize_signed_covariance(L, [(V, -1)], jitter=1e-12),
                               np.linalg.cholesky(P - np.outer(V, V)), rtol=RTOL)
    with caplog.at_level(logging.WARNING, logger="lunar_od.filters"):
        out = _refactorize_signed_covariance(np.eye(2), [(np.array([2.0, 0.0]), -1)], jitter=1e-12)
    assert np.all(np.isfinite(out)) and "smallest equilibrated eigenvalue -3" in caplog.text
    with pytest.raises(np.linalg.LinAlgError):
        _refactorize_signed_covariance(L, [(np.array([math.nan, 0.0, 0.0, 0.0]), -1)], jitter=1e-12)


@pytest.mark.parametrize("scale", [1e160, 1e-170])
def test_equilibrated_condition_of_a_scaled_normal_matrix(scale):
    condition, rank = _equilibrated_condition(scale * P, normal=True)
    assert condition == pytest.approx(COND_P, rel=1e-12) and rank == 4


def test_equilibrated_condition_reports_rank_loss_and_non_finite_input():
    assert _equilibrated_condition(np.c_[A[:, :3], np.zeros(4)], normal=False) == (math.inf, 3)
    assert _equilibrated_condition(np.full((2, 2), math.nan), normal=True) == (math.inf, 0)


# D6 fixed 2026-12-12 (owner-authorised estimators.py re-freeze): out-of-range columns are scaled by a power of two
# before the column norm, so 1e-300 to 1e300 give the unit-scale answer without an overflow or underflow warning.
@pytest.mark.parametrize("scale", [1e300, 1e200, 1e-200, 1e-300])
def test_d6_equilibrated_condition_of_a_large_design(scale):
    expected = float(np.linalg.cond(A / np.linalg.norm(A, axis=0))) ** 2
    with np.errstate(all="raise"):
        condition, rank = _equilibrated_condition(scale * A, normal=False)
    assert condition == pytest.approx(expected, rel=1e-12) and rank == 4


def test_equilibrated_condition_of_an_in_range_design_takes_the_unscaled_path_bitwise():
    """Columns inside [2**-480, 2**480] give exactly the pre-D6-fix formula (no frozen result changes)."""
    for scale in (1.0, 1e-140, 1e140):
        design = scale * A
        col = np.linalg.norm(design, axis=0)
        old = (float(np.linalg.cond(design / col)) ** 2, int(np.linalg.matrix_rank(design / col)))
        assert _equilibrated_condition(design, normal=False) == old
