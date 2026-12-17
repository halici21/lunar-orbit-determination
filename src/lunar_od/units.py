"""Unit conversions at the boundaries of the SI-internal code (common layer).

Internal unit system: SI (m, m/s, s, kg, rad). Code converts only at boundaries: SPICE
output, tracking-data ingestion, configuration input, and output or display. Each
conversion here has a test against a cited reference value (``tests/test_units.py``).

Sources (key ``nist_sp811_2008`` in ``docs/references.bib``): Thompson and Taylor (2008),
NIST Special Publication 811, section 4.3, Table 5 (the prefix kilo is 10^3), and
section 5.1.1, Table 6 (1 h = 3600 s; 1 d = 24 h = 86 400 s; 1 degree = (pi/180) rad).
"""
from __future__ import annotations

import math

from ._scimeta import scientific_method, source

__all__ = ["H_PER_DAY", "M_PER_KM", "RAD_PER_DEG", "S_PER_DAY", "S_PER_H", "days_to_h", "days_to_s",
           "deg_to_rad", "h_to_s", "km_to_m", "m_to_km", "rad_to_deg"]

#: Metres in one kilometre: the SI prefix kilo is the factor 10^3 (NIST SP 811 (2008), Table 5).
M_PER_KM: float = 1.0e3
#: Seconds in one hour (NIST SP 811 (2008), Table 6: 1 h = 3600 s).
S_PER_H: float = 3600.0
#: Hours in one day (NIST SP 811 (2008), Table 6: 1 d = 24 h).
H_PER_DAY: float = 24.0
#: Seconds in one day (NIST SP 811 (2008), Table 6: 1 d = 86 400 s).
S_PER_DAY: float = 86400.0
#: Radians in one degree of plane angle (NIST SP 811 (2008), Table 6: 1 degree = (pi/180) rad).
RAD_PER_DEG: float = math.pi / 180.0


def m_to_km(length_m: float) -> float:
    """``length_m`` metres in kilometres."""
    return length_m / M_PER_KM


@scientific_method("lunar_od.units.km_to_m", operation="units.length.convert")
@source("REF-NIST-SP811-2008", where="sec. 4.3, Table 5", review="equation_read")
def km_to_m(length_km: float) -> float:
    """``length_km`` kilometres in metres."""
    return length_km * M_PER_KM


@scientific_method("lunar_od.units.deg_to_rad", operation="units.angle.convert")
@source("REF-NIST-SP811-2008", where="sec. 5.1.1, Table 6", review="equation_read")
def deg_to_rad(angle_deg: float) -> float:
    """``angle_deg`` degrees in radians."""
    return angle_deg * RAD_PER_DEG


def rad_to_deg(angle_rad: float) -> float:
    """``angle_rad`` radians in degrees."""
    return angle_rad / RAD_PER_DEG


def h_to_s(duration_h: float) -> float:
    """``duration_h`` hours in seconds."""
    return duration_h * S_PER_H


def days_to_h(duration_days: float) -> float:
    """``duration_days`` days (of 86 400 s, not calendar days) in hours."""
    return duration_days * H_PER_DAY


def days_to_s(duration_days: float) -> float:
    """``duration_days`` days (of 86 400 s) in seconds, in one rounding step."""
    return duration_days * S_PER_DAY
