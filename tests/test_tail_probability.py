"""EU M8: chi-square tail values against mpmath at 60 digits (tests/fixtures/tail_reference.json).

The reference was made once by tools/make_tail_reference.py in an ephemeral environment with mpmath; mpmath is not a
project dependency. Arguments in the fixture are exact doubles, so the comparison measures the function, not the
rounding of its input. Tolerances are the gate G3 limits of the EU M8 predeclaration.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest
from scipy.stats import chi2

from lunar_od.filters import chi_square_nis_gate
from lunar_od.tail_probability import TailProbabilityError, chi2_log_sf, chi2_quantile_from_sigma

REFERENCE = json.loads((Path(__file__).parent / "fixtures" / "tail_reference.json").read_text(encoding="utf-8"))
SURVIVAL = REFERENCE["survival"]
QUANTILE = REFERENCE["quantile_from_sigma"]


def test_scipy_survival_is_accurate_where_it_does_not_underflow():
    errors = [abs(chi2.sf(float(r["x"]), r["dof"]) / float(r["sf"]) - 1.0)
              for r in SURVIVAL if float(r["sf"]) >= 1e-300]
    assert max(errors) <= 1e-13  # G3 limit; pilot maximum 3.5e-14


def test_log_survival_is_accurate_everywhere():
    errors = [abs(chi2_log_sf(float(r["x"]), r["dof"]) - float(r["log_sf"])) for r in SURVIVAL]
    assert max(errors) <= 1e-10  # G3 limit (absolute, in the log); pilot maximum 1.2e-11
    assert min(float(r["log_sf"]) for r in SURVIVAL) < -1e5  # the grid reaches far below the smallest double


def test_quantile_from_sigma_is_accurate_to_twenty_sigma():
    errors = [abs(chi2_quantile_from_sigma(r["dof"], float(r["sigma"])) / float(r["quantile"]) - 1.0) for r in QUANTILE]
    assert max(errors) <= 1e-13  # G3 limit; pilot maximum 1.2e-14


def test_scipy_logsf_underflows_where_chi2_log_sf_does_not():
    assert chi2.logsf(2000.0, 3) == -math.inf  # scipy: log(sf), and sf underflows to 0
    # mpmath 1.3.0 at 40 digits: log Q(1.5, 1000) = -996.42484049733324997; G3 absolute limit 1e-10
    assert chi2_log_sf(2000.0, 3) == pytest.approx(-996.4248404973332, abs=1e-10)


def test_domain():
    assert chi2_log_sf(0.0, 3) == 0.0 and chi2_log_sf(math.inf, 3) == -math.inf
    for bad in ((1.0, 0.0), (math.nan, 3), (1.0, math.inf)):
        with pytest.raises(TailProbabilityError):
            chi2_log_sf(*bad)
    for bad in ((0, 3.0), (1.5, 3.0), (2, -1.0), (2, math.nan), (2, 40.0)):
        with pytest.raises(TailProbabilityError):
            chi2_quantile_from_sigma(*bad)


def test_nis_gate_uses_the_upper_tail_to_twenty_sigma():
    """filters.chi_square_nis_gate (sigma path) since the 2026-12-12 fix: same accuracy, no refusal from 8.26 sigma."""
    errors = [abs(chi_square_nis_gate(r["dof"], sigma=float(r["sigma"])) / float(r["quantile"]) - 1.0)
              for r in QUANTILE]
    assert max(errors) <= 1e-13  # G3 limit, as for chi2_quantile_from_sigma; before the fix 5.2e-4 at 8 sigma
    for r in QUANTILE:  # the sigma path is chi2_quantile_from_sigma itself
        assert chi_square_nis_gate(r["dof"], sigma=float(r["sigma"])) == chi2_quantile_from_sigma(
            r["dof"], float(r["sigma"]))
    assert max(float(r["sigma"]) for r in QUANTILE) == 20.0


def test_nis_gate_probability_path_is_unchanged():
    assert chi_square_nis_gate(3, probability=0.99) == chi2.ppf(0.99, 3)
    for bad in (0.0, 1.0):
        with pytest.raises(ValueError):
            chi_square_nis_gate(3, probability=bad)
