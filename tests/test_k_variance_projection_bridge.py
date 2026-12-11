"""K_SRP variance = inverse squared projection residual (Lean-proved Schur bridge).

`_square_root_covariance_from_design` reports the K_SRP variance as the (K, K)
entry of the posterior covariance (AᵀA)⁻¹, where A is the whitened design
matrix plus any prior pseudo-observation rows. Linear algebra gives a second,
geometric expression for the same number:

    sigma_K**2 = 1 / || (I - P_S) h ||_W**2

where h is the K column, S is the span of the nuisance (state, bias) columns,
P_S is the W-orthogonal projection onto S and ||x||_W**2 = sum_i w_i x_i**2.
The denominator is the Schur complement of the nuisance block of the
information matrix (Tapley, Schutz and Born 2004, ``tapley2004sod``; the
section number is UNVERIFIED).

The identity, the K-only lower bound and the CD1 monotonicity statements are
machine-checked in Lean 4 + Mathlib (project ``lean_spec``, outside this
repository): ``LunarSpec.sigmaK_sq_eq_inv_margInfo``,
``LunarSpec.sigmaK_sq_ge_kOnly``, ``LunarSpec.margInfo_antitone`` and
``LunarSpec.margInfo_eq_zero_of_mem``; for the near-constant CD1 case
``LunarSpec.cd1_near_constant``, ``LunarSpec.cd1_near_constant_tight`` and
``LunarSpec.sigmaK_sq_ge_inv_unexplained``. These tests check that the
production code computes what the theorems describe.

Oracle: EXACT rational arithmetic (``fractions.Fraction``) of the projection
residual by Gram-Schmidt in the W inner product. It never forms or inverts the
normal matrix, so it is independent of both the production QR path and the
normal-matrix oracle of ``test_k_srp_square_root_covariance.py``. Every
float64 input is a dyadic rational, so the oracle has zero arithmetic error.

Units: synthetic design, dimensionless; the bookkeeping scale matrix is
non-identity on purpose, and the reported covariance is in physical units.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import numpy.typing as npt
import pytest

from lunar_od.estimators import (
    RankDeficientCovarianceError,
    _square_root_covariance_from_design,
)

N_STATE = 6
ROWS = 60

# Relative tolerance on sigma_K. Same bound as the R1COV exact-oracle test:
# float64 round-off (eps = 2.2e-16) amplified by the design condition number,
# which reaches 1e8 for the weakest K direction below (1e8 * 2.2e-16 ~ 2e-8 on
# sigma_K**2, ~1e-8 on sigma_K).
RTOL_SIGMA = 1e-8


def _scale(n: int) -> npt.NDArray[np.float64]:
    """Non-identity bookkeeping scale (position, velocity, extra, K)."""
    diag = [1e6, 1e6, 1e6, 1e3, 1e3, 1e3] + [1.0] * (n - N_STATE - 1) + [1e-2]
    return np.diag(diag)


def _design(weak: float, seed: int = 23) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """A 6-state + K design whose weakest scaled singular direction has size ``weak``.

    The columns are in physical units: ``h_full @ _scale(7)`` is the unit-order
    matrix with the prescribed singular values, as the bookkeeping scale is meant
    to equilibrate a physical design. Returns ``(h_full, w_diag)`` with
    non-uniform weights, seeded.
    """
    n = N_STATE + 1
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((ROWS, n)))
    v, _ = np.linalg.qr(rng.standard_normal((n, n)))
    sv = np.concatenate([np.geomspace(1.0, 0.5, n - 1), [weak]])
    h_full = (q @ (sv[:, None] * v.T)) / np.diag(_scale(n))[None, :]
    w_diag = rng.uniform(0.5, 2.0, ROWS)
    return h_full, w_diag


def _exact_residual_sq(
    nuisance: npt.NDArray[np.float64],
    h_k: npt.NDArray[np.float64],
    w_diag: npt.NDArray[np.float64],
) -> Fraction:
    """|| (I - P_S) h ||_W**2 exactly, by Gram-Schmidt in the W inner product."""
    w = [Fraction(float(x)) for x in w_diag]

    def inner(a: list[Fraction], b: list[Fraction]) -> Fraction:
        return sum((wi * ai * bi for wi, ai, bi in zip(w, a, b)), Fraction(0))

    basis: list[tuple[list[Fraction], Fraction]] = []
    for col in np.asarray(nuisance, float).T:
        v = [Fraction(float(x)) for x in col]
        for q, qq in basis:
            c = inner(v, q) / qq
            v = [vi - c * qi for vi, qi in zip(v, q)]
        vv = inner(v, v)
        if vv == 0:
            raise ZeroDivisionError("nuisance columns are exactly dependent")
        basis.append((v, vv))
    r = [Fraction(float(x)) for x in h_k]
    for q, qq in basis:
        c = inner(r, q) / qq
        r = [ri - c * qi for ri, qi in zip(r, q)]
    return inner(r, r)


def _sigma_k(h_full, w_diag, prior_inv) -> float:
    n = h_full.shape[1]
    cov, _ = _square_root_covariance_from_design(h_full, w_diag, prior_inv, _scale(n))
    return float(np.sqrt(cov[n - 1, n - 1]))


def _pass_bias_columns(n_passes: int) -> npt.NDArray[np.float64]:
    """One constant-bias column per pass; rows split into equal contiguous passes."""
    cols = np.zeros((ROWS, n_passes))
    for p, rows in enumerate(np.array_split(np.arange(ROWS), n_passes)):
        cols[rows, p] = 1.0
    return cols


# ======================================================================
# The bridge identity (Lean: sigmaK_sq_eq_inv_margInfo)
# ======================================================================
@pytest.mark.parametrize("weak", [1e-2, 1e-4, 1e-6, 1e-8])
def test_k_variance_is_inverse_projection_residual(weak):
    h_full, w = _design(weak)
    n = h_full.shape[1]
    residual_sq = _exact_residual_sq(h_full[:, :N_STATE], h_full[:, N_STATE], w)
    expected = float(np.sqrt(1.0 / float(residual_sq)))
    assert _sigma_k(h_full, w, np.zeros((n, n))) == pytest.approx(expected, rel=RTOL_SIGMA)


def test_k_prior_adds_its_information_to_the_residual():
    """A K prior is one more row of A with zero nuisance entries.

    The Lean theorem holds for any A, so with prior variance sigma0**2:
    sigma_K**2 = 1 / (|| (I - P_S) h ||_W**2 + 1 / sigma0**2).
    """
    h_full, w = _design(1e-5)
    n = h_full.shape[1]
    residual_sq = _exact_residual_sq(h_full[:, :N_STATE], h_full[:, N_STATE], w)
    # Prior information equal to the data information, so the prior halves the
    # K variance: a test that a prior row reaches the answer at full weight.
    sigma0 = float(np.sqrt(1.0 / float(residual_sq)))
    prior_inv = np.zeros((n, n))
    prior_inv[n - 1, n - 1] = 1.0 / sigma0**2
    expected = float(np.sqrt(1.0 / float(residual_sq + Fraction(prior_inv[n - 1, n - 1]))))
    assert _sigma_k(h_full, w, prior_inv) == pytest.approx(expected, rel=RTOL_SIGMA)
    assert expected == pytest.approx(sigma0 / np.sqrt(2.0), rel=1e-12)  # float64 round-off only


# ======================================================================
# CD1 consequences (Lean: margInfo_antitone, sigmaK_sq_ge_kOnly)
# ======================================================================
def test_per_pass_biases_inflate_k_variance_as_the_projection_predicts():
    h_full, w = _design(1e-4)
    state, h_k = h_full[:, :N_STATE], h_full[:, N_STATE]
    k_only = float(np.sqrt(1.0 / float(_exact_residual_sq(np.zeros((ROWS, 0)), h_k, w))))
    sigmas = [_sigma_k(h_full, w, np.zeros((N_STATE + 1,) * 2))]
    for n_passes in (2, 4):
        nuisance = np.hstack([state, _pass_bias_columns(n_passes)])
        design = np.hstack([nuisance, h_k[:, None]])
        n = design.shape[1]
        sigma = _sigma_k(design, w, np.zeros((n, n)))
        expected = float(np.sqrt(1.0 / float(_exact_residual_sq(nuisance, h_k, w))))
        assert sigma == pytest.approx(expected, rel=RTOL_SIGMA)
        sigmas.append(sigma)
    # Nested nuisance spans (state < state+2 biases < state+4 biases): sigma_K
    # can only grow, and never falls below the K-only value.
    assert k_only <= sigmas[0] <= sigmas[1] <= sigmas[2]


def test_k_signature_inside_the_bias_span_has_no_finite_variance():
    """CD1-4/CD1-5: a K column constant over each pass is fully absorbed.

    The projection residual is exactly zero, so no finite sigma_K exists; the
    production path must fail closed rather than return a number.
    """
    h_full, w = _design(1e-4)
    biases = _pass_bias_columns(2)
    h_k = biases @ np.array([0.75, -1.25])
    nuisance = np.hstack([h_full[:, :N_STATE], biases])
    assert _exact_residual_sq(nuisance, h_k, w) == 0
    design = np.hstack([nuisance, h_k[:, None]])
    n = design.shape[1]
    with pytest.raises(RankDeficientCovarianceError):
        _square_root_covariance_from_design(design, w, np.zeros((n, n)), _scale(n))


# ======================================================================
# Near-constant CD1 (Lean: cd1_near_constant, cd1_near_constant_tight,
# sigmaK_sq_ge_inv_unexplained)
# ======================================================================
# With free per-pass biases, the K information left is at most the weighted
# within-pass variation V(c) = sum_r w_r (k_r - c_{pass r})**2 of the raw K
# partial, for ANY per-pass levels c; so sigma_K**2 >= 1 / V(c). The bound is
# attained when the nuisance is the biases only and c is the weighted pass mean.
N_PASSES = 4


def _pass_labels() -> npt.NDArray[np.int64]:
    labels = np.zeros(ROWS, dtype=np.int64)
    for p, rows in enumerate(np.array_split(np.arange(ROWS), N_PASSES)):
        labels[rows] = p
    return labels


def _near_constant_k(delta: float, seed: int = 31) -> npt.NDArray[np.float64]:
    """Raw K partial: a per-pass level plus a relative within-pass variation ``delta``.

    Physical units as in ``_design``: ``k * 1e-2`` (the K bookkeeping scale) is
    unit order.
    """
    rng = np.random.default_rng(seed)
    levels = rng.uniform(0.5, 1.5, N_PASSES)
    return (levels[_pass_labels()] + delta * rng.standard_normal(ROWS)) / 1e-2


def _exact_within_pass_variation(
    k: npt.NDArray[np.float64],
    w_diag: npt.NDArray[np.float64],
    *,
    weighted_mean: bool,
) -> Fraction:
    """V(c) = sum_r w_r (k_r - c_{pass r})**2 exactly, c = per-pass (weighted) mean."""
    labels = _pass_labels()
    kf = [Fraction(float(x)) for x in k]
    wf = [Fraction(float(x)) for x in w_diag]
    total = Fraction(0)
    for p in range(N_PASSES):
        rows = [r for r in range(ROWS) if labels[r] == p]
        if weighted_mean:
            level = sum((wf[r] * kf[r] for r in rows), Fraction(0)) / sum(
                (wf[r] for r in rows), Fraction(0))
        else:
            level = sum((kf[r] for r in rows), Fraction(0)) / len(rows)
        total += sum((wf[r] * (kf[r] - level) ** 2 for r in rows), Fraction(0))
    return total


@pytest.mark.parametrize("delta", [1e-2, 1e-4, 1e-6])
def test_near_constant_k_variance_is_bounded_by_within_pass_variation(delta):
    """State and per-pass biases in the nuisance: sigma_K >= 1 / sqrt(V(c))."""
    h_full, w = _design(1e-2)
    k = _near_constant_k(delta)
    nuisance = np.hstack([h_full[:, :N_STATE], _pass_bias_columns(N_PASSES)])
    design = np.hstack([nuisance, k[:, None]])
    n = design.shape[1]
    sigma = _sigma_k(design, w, np.zeros((n, n)))
    # The bridge still holds here, so the bound is tested against a verified sigma_K.
    exact = float(np.sqrt(1.0 / float(_exact_residual_sq(nuisance, k, w))))
    assert sigma == pytest.approx(exact, rel=RTOL_SIGMA)
    for weighted_mean in (True, False):
        bound = float(np.sqrt(1.0 / float(
            _exact_within_pass_variation(k, w, weighted_mean=weighted_mean))))
        assert sigma >= bound * (1.0 - RTOL_SIGMA)


def test_near_constant_bound_is_attained_with_bias_only_nuisance():
    """Biases only in the nuisance: sigma_K = 1 / sqrt(V(weighted pass mean))."""
    _, w = _design(1e-2)
    k = _near_constant_k(1e-4)
    design = np.hstack([_pass_bias_columns(N_PASSES), k[:, None]])
    n = design.shape[1]
    scale = np.diag([1.0] * N_PASSES + [1e-2])
    cov, _ = _square_root_covariance_from_design(design, w, np.zeros((n, n)), scale)
    expected = float(np.sqrt(1.0 / float(
        _exact_within_pass_variation(k, w, weighted_mean=True))))
    assert float(np.sqrt(cov[n - 1, n - 1])) == pytest.approx(expected, rel=RTOL_SIGMA)
