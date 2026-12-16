"""Scenario initial orbit and epoch (desktop work package D5b).

A scenario may name its own epoch (UTC) and initial orbit instead of the ones in
``fixtures/spice_snapshots.json``. The orbit is a set of Keplerian elements of the state
in a lunar principal-axes frame (``MOON_PA_DE440`` or ``MOON_PA_DE421``) at the epoch:
the frame's axes rotate with the Moon, and the elements describe the position and the
velocity relative to those rotating axes. This is the convention of the fixture itself
(``tests/export_python_port_spice_fixtures.m``): its 100 km polar circular orbit is a
principal-axes state that SPICE ``sxform`` (frame and its rotation rate) turns into the
Moon-centred J2000 (MCI J2000) state. A rotation without the rate term differs from the
fixture state by 4.8 m/s.

Units: SI (m, m/s, s, rad). The epoch is UTC; ``et_tdb_s`` is SPICE ET (TDB seconds past
J2000).

Sources:

* Vallado (2013), *Fundamentals of Astrodynamics and Applications*, 4th ed., Algorithm 10
  (COE2RV), key ``vallado_2013``: elements to position and velocity through the perifocal
  frame.
* NAIF SPICE ``sxform`` and ``str2et`` (keys ``naif_sxform`` and
  ``naif_time_required_reading``).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from datetime import date
from typing import Any

import numpy as np
from numpy.typing import NDArray

from lunar_od.constants import R_MOON_M

__all__ = [
    "ALLOWED_INITIAL_ORBIT_FRAMES",
    "MoonPaOrbit",
    "initial_orbit_from_mapping",
    "initial_state_mci_j2000",
    "keplerian_state",
    "require_complete_initial_conditions",
    "validate_epoch_utc",
]

#: Versioned lunar principal-axes frames an initial orbit may name (``spice_loader``).
ALLOWED_INITIAL_ORBIT_FRAMES = ("MOON_PA_DE440", "MOON_PA_DE421")
_ORBIT_KEYS = ("semi_major_axis_m", "eccentricity", "inclination_rad", "raan_rad",
               "argp_rad", "true_anomaly_rad", "frame")
# Calendar date and time of day as str2et reads it; second 60 is a UTC leap second.
_EPOCH_UTC = re.compile(r"(\d{4})-(\d{2})-(\d{2})[ T]([01]\d|2[0-3]):([0-5]\d):([0-5]\d|60)(\.\d{1,9})?")


@dataclass(frozen=True)
class MoonPaOrbit:
    """Keplerian elements of the initial state in a lunar principal-axes frame.

    The periapsis must lie above the lunar mean sphere (``R_MOON_M``), and the orbit must
    be elliptic (0 <= e < 1); the inclination is in [0, pi] rad.
    """

    semi_major_axis_m: float
    eccentricity: float
    inclination_rad: float
    raan_rad: float
    argp_rad: float
    true_anomaly_rad: float
    frame: str = "MOON_PA_DE440"

    def __post_init__(self) -> None:
        for key in _ORBIT_KEYS[:-1]:
            value = getattr(self, key)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f"initial_orbit_moon_pa.{key} must be a finite number.")
            object.__setattr__(self, key, float(value))
        if not 0.0 <= self.eccentricity < 1.0:
            raise ValueError("initial_orbit_moon_pa.eccentricity must be in [0, 1) (elliptic orbit).")
        if not 0.0 <= self.inclination_rad <= math.pi:
            raise ValueError("initial_orbit_moon_pa.inclination_rad must be in [0, pi].")
        if self.semi_major_axis_m * (1.0 - self.eccentricity) <= R_MOON_M:
            raise ValueError("initial_orbit_moon_pa: the periapsis lies inside the Moon "
                             f"(radius {R_MOON_M:.0f} m).")
        if self.frame not in ALLOWED_INITIAL_ORBIT_FRAMES:
            raise ValueError(f"initial_orbit_moon_pa.frame must be one of {ALLOWED_INITIAL_ORBIT_FRAMES}.")


def initial_orbit_from_mapping(value: Any) -> MoonPaOrbit | None:
    """Parse ``initial_orbit_moon_pa`` of a scenario file: ``None`` or an object with every element."""
    if value is None or isinstance(value, MoonPaOrbit):
        return value
    if not isinstance(value, dict):
        raise ValueError("initial_orbit_moon_pa must be an object or null.")
    unknown = sorted(set(value) - set(_ORBIT_KEYS))
    missing = [key for key in _ORBIT_KEYS[:-1] if key not in value]
    if unknown or missing:
        raise ValueError(f"initial_orbit_moon_pa: unknown {unknown}, missing {missing}.")
    return MoonPaOrbit(**value)


def validate_epoch_utc(value: Any) -> str | None:
    """Return a UTC epoch ``YYYY-MM-DD HH:MM:SS[.fff]`` (``T`` also allowed) unchanged, or ``None``."""
    if value is None:
        return None
    match = _EPOCH_UTC.fullmatch(value) if isinstance(value, str) else None
    if match is None:
        raise ValueError("epoch_utc must read YYYY-MM-DD HH:MM:SS (UTC), for example 2027-03-02 23:32:37.")
    try:
        date(int(match.group(1)), int(match.group(2)), int(match.group(3)))
    except ValueError as exc:
        raise ValueError(f"epoch_utc {value!r} is not a calendar date.") from exc
    return value


def require_complete_initial_conditions(epoch_utc: str | None, orbit: MoonPaOrbit | None) -> None:
    """Both or neither: an orbit in a rotating frame means nothing without its epoch, and the
    fixture's state belongs to the fixture's epoch."""
    if (epoch_utc is None) != (orbit is None):
        raise ValueError("epoch_utc and initial_orbit_moon_pa must be given together (or both omitted).")


def keplerian_state(orbit: MoonPaOrbit, mu_m3_s2: float) -> NDArray[np.float64]:
    """Position (m) and velocity (m/s) in the orbit's frame, Vallado (2013) Algorithm 10."""
    e, nu = orbit.eccentricity, orbit.true_anomaly_rad
    p = orbit.semi_major_axis_m * (1.0 - e * e)
    radius = p / (1.0 + e * math.cos(nu))
    speed = math.sqrt(mu_m3_s2 / p)
    r_pqw = np.array([radius * math.cos(nu), radius * math.sin(nu), 0.0])
    v_pqw = np.array([-speed * math.sin(nu), speed * (e + math.cos(nu)), 0.0])
    rotation = _perifocal_to_frame(orbit.inclination_rad, orbit.raan_rad, orbit.argp_rad)
    return np.concatenate([rotation @ r_pqw, rotation @ v_pqw])


def initial_state_mci_j2000(orbit: MoonPaOrbit, et_tdb_s: float, mu_m3_s2: float) -> NDArray[np.float64]:
    """MCI J2000 state (m, m/s) of ``orbit`` at ``et_tdb_s``; needs the frame's kernels furnished."""
    import spiceypy as spice

    transform = np.asarray(spice.sxform(orbit.frame, "J2000", float(et_tdb_s)), dtype=float)
    return transform @ keplerian_state(orbit, mu_m3_s2)


def _perifocal_to_frame(inclination: float, raan: float, argp: float) -> NDArray[np.float64]:
    """Rotation ROT3(-raan) ROT1(-i) ROT3(-argp) from the perifocal frame (Vallado 2013, Alg. 10)."""
    cr, sr = math.cos(raan), math.sin(raan)
    ci, si = math.cos(inclination), math.sin(inclination)
    ca, sa = math.cos(argp), math.sin(argp)
    return np.array([
        [cr * ca - sr * sa * ci, -cr * sa - sr * ca * ci, sr * si],
        [sr * ca + cr * sa * ci, -sr * sa + cr * ca * ci, -cr * si],
        [sa * si, ca * si, ci],
    ])
