"""``lunar_od.units`` against cited reference values (L0 analytic).

References (``nist_sp811_2008`` in ``docs/references.bib``): Thompson and Taylor (2008),
NIST SP 811, section 4.3, Table 5: the prefix kilo (k) is the factor 10^3, so
1 km = 1000 m; section 5.1.1, Table 6: 1 h = 3600 s and 1 d = 24 h = 86 400 s.
"""
import pytest

from lunar_od import units


def test_one_kilometre_is_one_thousand_metres():
    assert units.M_PER_KM == 1000.0
    # Exact: the operands and the quotients are integers below 2**53.
    assert units.m_to_km(1000.0) == 1.0
    assert units.m_to_km(384_400_000.0) == 384_400.0


def test_a_fractional_length_converts_within_float64_rounding():
    # The input, the division and the reference literal each round once (at most 2**-53
    # relative), so three roundings stay below 2**-51.
    assert units.m_to_km(1838.1) == pytest.approx(1.8381, rel=2.0**-51)


def test_one_hour_is_3600_seconds_and_one_day_is_24_hours():
    assert units.S_PER_H == 3600.0 and units.H_PER_DAY == 24.0 and units.S_PER_DAY == 86_400.0
    # Exact: integers below 2**53.
    assert units.h_to_s(1.0) == 3600.0
    assert units.days_to_h(1.0) == 24.0
    assert units.h_to_s(units.days_to_h(1.0)) == 86_400.0
    assert units.h_to_s(units.days_to_h(365.0)) == 31_536_000.0
    assert units.days_to_s(1.0) == 86_400.0 and units.days_to_s(365.0) == 31_536_000.0


def test_a_fractional_time_converts_within_float64_rounding():
    # Input, product and reference literal each round once (at most 2**-53 relative).
    assert units.h_to_s(0.1) == pytest.approx(360.0, rel=2.0**-51)
    assert units.days_to_h(0.1) == pytest.approx(2.4, rel=2.0**-51)
    assert units.days_to_s(0.1) == pytest.approx(8640.0, rel=2.0**-51)
