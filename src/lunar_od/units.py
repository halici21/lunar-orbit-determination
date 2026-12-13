"""Unit conversions at the boundaries of the SI-internal code (common layer).

Internal unit system: SI (m, m/s, s, kg, rad). Code converts only at boundaries: SPICE
output, tracking-data ingestion, configuration input, and output or display. Each
conversion here has a test against a cited reference value (``tests/test_units.py``).

Sources (key ``nist_sp811_2008`` in ``docs/references.bib``): Thompson and Taylor (2008),
NIST Special Publication 811, section 4.3, Table 5 (the prefix kilo is 10^3), and
section 5.1.1, Table 6 (1 h = 3600 s; 1 d = 24 h = 86 400 s).
"""
from __future__ import annotations

__all__ = ["H_PER_DAY", "M_PER_KM", "S_PER_DAY", "S_PER_H", "days_to_h", "days_to_s", "h_to_s", "m_to_km"]

#: Metres in one kilometre: the SI prefix kilo is the factor 10^3 (NIST SP 811 (2008), Table 5).
M_PER_KM: float = 1.0e3
#: Seconds in one hour (NIST SP 811 (2008), Table 6: 1 h = 3600 s).
S_PER_H: float = 3600.0
#: Hours in one day (NIST SP 811 (2008), Table 6: 1 d = 24 h).
H_PER_DAY: float = 24.0
#: Seconds in one day (NIST SP 811 (2008), Table 6: 1 d = 86 400 s).
S_PER_DAY: float = 86400.0


def m_to_km(length_m: float) -> float:
    """``length_m`` metres in kilometres."""
    return length_m / M_PER_KM


def h_to_s(duration_h: float) -> float:
    """``duration_h`` hours in seconds."""
    return duration_h * S_PER_H


def days_to_h(duration_days: float) -> float:
    """``duration_days`` days (of 86 400 s, not calendar days) in hours."""
    return duration_days * H_PER_DAY


def days_to_s(duration_days: float) -> float:
    """``duration_days`` days (of 86 400 s) in seconds, in one rounding step."""
    return duration_days * S_PER_DAY
