"""Prior-whitened information spectrum of a linearised least-squares problem with a Gaussian prior.

Problem: measurements with partials ``H`` (m x n, rows in measurement units per parameter unit) and weights ``w``
(inverse variances, length m); prior covariance ``P0 = L L^T`` with ``L`` lower triangular. The normal matrix is
``N = H^T W H + P0^-1`` (Tapley, Schutz & Born 2004, Section 4.6; key ``tapley2004sod``). With

    M = W^1/2 H L = U S V^T   (singular value decomposition),

the prior-whitened normal matrix is ``L^T N L = I + M^T M = V (I + S^2) V^T``. Hence:

* ``sigma_i`` (the singular values of ``M``, dimensionless) compare data and prior along direction ``v_i``: the data
  information is ``sigma_i^2`` times the prior information. ``sigma_i > 1`` means the data dominate the prior there.
* The posterior covariance is ``P = (L V) diag(1 / (1 + sigma_i^2)) (L V)^T``; with fewer rows than parameters the
  missing ``sigma_i`` are 0. The normal matrix is never formed, so its squared condition number never enters
  (Golub & Van Loan 2013, Sections 2.4 and 5.3; key ``golub2013``; Phase 17-R1M showed the cost of forming it).
* The ``sigma_i`` do not depend on the units of the parameters: a diagonal rescaling ``D`` changes ``H`` to ``H D^-1``
  and ``L`` to ``D L``, and ``M`` stays the same.

``information_spectrum`` returns the spectrum, the directions in parameter space (``L v_i``), the posterior covariance
and the ratio of posterior to prior standard deviation per parameter. The idea to report data-versus-prior
directions follows ADR-0438 of Stats-Lab (github.com/ayberkdt/Stats-Lab); no code is copied. The information is that
of one linearisation point. Study: docs/validation/eu-m8-information-spectrum-2026-12-12.md.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.exceptions import LunarODError

__all__ = ["InformationSpectrum", "InformationSpectrumError", "information_spectrum"]


class InformationSpectrumError(LunarODError, ValueError):
    """The design, the weights or the prior root are not usable."""


@dataclass(frozen=True)
class InformationSpectrum:
    """Spectrum of ``M = W^1/2 H L`` and the posterior it implies (module docstring).

    ``singular_values`` are in descending order, length n (zeros added when m < n). Column ``i`` of
    ``whitened_directions`` is ``v_i``; column ``i`` of ``parameter_directions`` is ``L v_i`` (parameter units).
    ``condition_number`` is ``sigma_max / sigma_min`` (inf when ``sigma_min`` is 0).
    """

    singular_values: NDArray[np.float64]
    whitened_directions: NDArray[np.float64]
    parameter_directions: NDArray[np.float64]
    data_dominant_count: int
    posterior_covariance: NDArray[np.float64]
    posterior_to_prior_sd: NDArray[np.float64]
    condition_number: float


def _checked(design: ArrayLike, weights: ArrayLike, prior_root: ArrayLike):
    h = np.asarray(design, dtype=float)
    w = np.asarray(weights, dtype=float)
    lower = np.asarray(prior_root, dtype=float)
    if h.ndim != 2 or h.shape[1] == 0 or w.shape != (h.shape[0],) or lower.shape != (h.shape[1], h.shape[1]):
        raise InformationSpectrumError("need design (m, n), weights (m,) and prior_root (n, n).")
    if not (np.all(np.isfinite(h)) and np.all(np.isfinite(w)) and np.all(np.isfinite(lower))):
        raise InformationSpectrumError("design, weights and prior_root must be finite.")
    if np.any(w <= 0.0):
        raise InformationSpectrumError("weights must be positive (inverse variances).")
    if np.any(np.triu(lower, 1) != 0.0) or np.any(np.diag(lower) == 0.0):
        raise InformationSpectrumError("prior_root must be lower triangular with a non-zero diagonal.")
    return h, w, lower


def information_spectrum(design: ArrayLike, weights: ArrayLike, prior_root: ArrayLike) -> InformationSpectrum:
    """Spectrum of ``W^1/2 H L``, posterior covariance and posterior/prior sd ratios; ``P0 = L L^T``."""
    h, w, lower = _checked(design, weights, prior_root)
    n = h.shape[1]
    whitened = (np.sqrt(w)[:, None] * h) @ lower
    _, values, vt = np.linalg.svd(whitened, full_matrices=True)
    sigma = np.zeros(n)
    sigma[: values.size] = values
    directions = lower @ vt.T
    posterior = (directions / (1.0 + sigma**2)) @ directions.T
    posterior = 0.5 * (posterior + posterior.T)
    prior_sd = np.sqrt(np.einsum("ij,ij->i", lower, lower))
    smallest = float(sigma[-1])
    return InformationSpectrum(
        singular_values=sigma, whitened_directions=vt.T, parameter_directions=directions,
        data_dominant_count=int(np.sum(sigma > 1.0)), posterior_covariance=posterior,
        posterior_to_prior_sd=np.sqrt(np.diag(posterior)) / prior_sd,
        condition_number=float(sigma[0] / smallest) if smallest > 0.0 else float("inf"))
