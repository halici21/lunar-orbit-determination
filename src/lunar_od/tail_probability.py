"""Chi-square tail quantities that stay accurate far in the tail.

* ``chi2_quantile_from_sigma(dimension, sigma)``: the chi-square quantile that contains the same probability as the
  two-sided Gaussian interval ``+/- sigma``. The upper tail ``q = erfc(sigma / sqrt 2)`` is passed to
  ``scipy.stats.chi2.isf``. Forming ``1 - q = erf(sigma / sqrt 2)`` first, as ``filters.chi_square_nis_gate`` does,
  loses ``q`` to round-off: relative error 5.7e-4 at 8 sigma and a refusal from about 8.3 sigma (EU M8 pilot).
* ``chi2_log_sf(x, dof)``: ``log P(chi2_dof > x)``. ``scipy.stats.chi2.logsf`` is ``log(sf)`` and gives ``-inf``
  once ``sf`` underflows (below about 1e-308). Where ``scipy.special.gammaincc`` is above 1e-280 its logarithm is
  used; beyond that, ``log Gamma(a, z)`` with ``a = dof / 2``, ``z = x / 2`` comes from the continued fraction of
  DLMF 8.9.2 (key ``dlmf``) in its even contracted form, evaluated by the modified Lentz algorithm (Thompson &
  Barnett 1986, Section 3; key ``thompson1986``), and ``log Gamma(a)`` is subtracted.

Both are checked against mpmath values at 60 digits (tests/fixtures/tail_reference.json, made by
tools/make_tail_reference.py). Study: docs/validation/eu-m8-information-spectrum-2026-12-12.md.
"""
from __future__ import annotations

import math

from scipy.special import erfc, gammaincc, gammaln
from scipy.stats import chi2

from lunar_od._scimeta import scientific_method, source
from lunar_od.exceptions import LunarODError

__all__ = ["TailProbabilityError", "chi2_log_sf", "chi2_quantile_from_sigma"]

# Below this value gammaincc is replaced by the continued fraction: 1e-280 keeps a margin of 1e28 above the smallest
# normal double, so the relative error of gammaincc (pilot: at most 3.5e-14) is not yet degraded by subnormals.
_DIRECT_LIMIT = 1e-280
_LENTZ_TINY = 1e-300  # replaces a zero denominator in the modified Lentz algorithm (Thompson & Barnett 1986)
_LENTZ_TOLERANCE = 1e-16  # stop when the last factor is within 1e-16 of 1 (below the double spacing near 1)
_LENTZ_MAX_TERMS = 1000  # for z >= a + 1 the fraction converges in well under 100 terms (pilot)


class TailProbabilityError(LunarODError, ValueError):
    """The argument is outside the domain of the function."""


def chi2_quantile_from_sigma(dimension: int, sigma: float) -> float:
    """Chi-square quantile with ``dimension`` degrees of freedom and upper tail ``erfc(sigma / sqrt 2)``."""
    if int(dimension) != dimension or dimension <= 0:
        raise TailProbabilityError("dimension must be a positive integer.")
    if not math.isfinite(sigma) or sigma <= 0.0:
        raise TailProbabilityError("sigma must be finite and positive.")
    upper_tail = float(erfc(sigma / math.sqrt(2.0)))
    if upper_tail == 0.0:  # sigma above about 38.5: the tail itself underflows
        raise TailProbabilityError("sigma is too large: the Gaussian tail underflows.")
    return float(chi2.isf(upper_tail, int(dimension)))


def _log_upper_gamma_fraction(a: float, z: float) -> float:
    """``log Gamma(a, z)`` for ``z >= a + 1`` from the even contraction of DLMF 8.9.2 (modified Lentz)."""
    b = z + 1.0 - a
    c = 1.0 / _LENTZ_TINY
    d = 1.0 / b
    h = d
    for i in range(1, _LENTZ_MAX_TERMS):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = 1.0 / (d if abs(d) > _LENTZ_TINY else _LENTZ_TINY)
        c = b + an / c
        c = c if abs(c) > _LENTZ_TINY else _LENTZ_TINY
        factor = d * c
        h *= factor
        if abs(factor - 1.0) < _LENTZ_TOLERANCE:
            return -z + a * math.log(z) + math.log(h)
    raise TailProbabilityError("the continued fraction did not converge.")


@scientific_method("lunar_od.tail_probability.chi2_log_sf", operation="statistics.chi_square.log_survival")
@source("REF-DLMF", where="eq. 8.9.2", review="equation_read", relation="adapts",
        note="even contraction of the fraction, used only below 1e-280; gammaincc above")
def chi2_log_sf(x: float, dof: float) -> float:
    """``log P(chi2_dof > x)``, accurate also where the probability is below the smallest double."""
    if not math.isfinite(dof) or dof <= 0.0 or math.isnan(x):
        raise TailProbabilityError("dof must be finite and positive and x not NaN.")
    if x <= 0.0:
        return 0.0
    if math.isinf(x):
        return -math.inf
    a, z = 0.5 * dof, 0.5 * x
    direct = float(gammaincc(a, z))
    if direct > _DIRECT_LIMIT or z < a + 1.0:
        return math.log(direct)
    return _log_upper_gamma_fraction(a, z) - float(gammaln(a))
