"""Epoch and initial orbit of a Senaryo form (desktop work package D5b).

The form keeps the two scenario-config fields of ``lunar_od.initial_orbit``: ``epoch_utc``
and the initial orbit (Keplerian elements of the state in a rotating lunar principal-axes
frame at the epoch). Both are ``None`` (the run uses ``fixtures/spice_snapshots.json``) or
both are set. The orbit designer sends its elements here; an epoch edited on the form
takes the fixture's elements in ``MOON_PA_DE440``, the project's default lunar
orientation. The MCI J2000 state needs SPICE, so the run (and the geometry preview)
computes it, not this module.

Units: SI (m, rad) in the stored orbit; km and degrees only on the page.
"""
from __future__ import annotations

import json
from dataclasses import asdict
from datetime import datetime
from functools import lru_cache

from lunar_od.constants import R_MOON_M
from lunar_od.initial_orbit import MoonPaOrbit, initial_orbit_from_mapping, validate_epoch_utc
from lunar_od.units import deg_to_rad, km_to_m, m_to_km, rad_to_deg
from services.project_paths import PYTHON_PORT

__all__ = ["DEFAULT_ORBIT_FRAME", "EPOCH_RANGE_UTC", "designer_orbit", "fixture_epoch_utc", "fixture_initial_orbit",
           "normalized_initial_conditions", "orbit_summary"]

FIXTURE_PATH = PYTHON_PORT / "fixtures" / "spice_snapshots.json"
#: Lunar orientation of an orbit made on the desktop (``lunar_od.initial_orbit``).
DEFAULT_ORBIT_FRAME = "MOON_PA_DE440"
#: Epochs the form takes. Station Earth orientation comes from the high-precision file from
#: 2000-01-01 and the long prediction file to 2125 (``lunar_od.spice_loader``); the pre-run
#: check tests the run's own span. Whole seconds, no leap second: the epoch edit shows them.
EPOCH_RANGE_UTC = ("2000-01-01 00:00:00", "2124-12-31 23:59:59")
_EPOCH_FORMAT = "%Y-%m-%d %H:%M:%S"


@lru_cache(maxsize=1)
def _fixture() -> dict:
    return json.loads(FIXTURE_PATH.read_text(encoding="utf-8"))


def fixture_epoch_utc() -> str:
    """Epoch (UTC) of the run fixture."""
    return str(_fixture()["epoch_utc"])


def fixture_initial_orbit() -> dict:
    """The fixture's elements (its 100 km polar circular orbit) in ``DEFAULT_ORBIT_FRAME``."""
    initial = _fixture()["initial_state"]
    elements = initial["orbit"]
    orbit = MoonPaOrbit(initial["semi_major_axis_m"], elements["ecc"], elements["inc_rad"],
                        elements["raan_rad"], elements["argp_rad"], elements["nu_rad"], DEFAULT_ORBIT_FRAME)
    return asdict(orbit)


def designer_orbit(a_minus_radius_km: float, eccentricity: float, inclination_deg: float,
                   raan_deg: float, argp_deg: float, true_anomaly_deg: float) -> dict:
    """Elements of the orbit designer (a − R_Ay in km, angles in degrees) as a stored orbit.

    Raises ``ValueError`` (Turkish) for an orbit the run would refuse, such as a periapsis
    inside the Moon.
    """
    try:
        orbit = MoonPaOrbit(R_MOON_M + km_to_m(a_minus_radius_km), eccentricity, deg_to_rad(inclination_deg),
                            deg_to_rad(raan_deg), deg_to_rad(argp_deg), deg_to_rad(true_anomaly_deg),
                            DEFAULT_ORBIT_FRAME)
    except ValueError as exc:
        raise ValueError(f"Başlangıç yörüngesi: {exc}") from exc
    return asdict(orbit)


def normalized_initial_conditions(epoch_utc: object, orbit: object) -> tuple[str, dict] | None:
    """``(epoch, orbit)`` as the scenario config takes them, ``None`` for the fixture.

    Raises ``ValueError`` whose message starts with the form field it names.
    """
    if epoch_utc is None and orbit is None:
        return None
    if epoch_utc is None or orbit is None:
        raise ValueError("Epok ve başlangıç yörüngesi birlikte verilmeli; fikstüre dönmek için ikisi de boş olmalı.")
    try:
        epoch = validate_epoch_utc(epoch_utc)
    except ValueError as exc:
        raise ValueError(f"Epok (UTC): {exc}") from exc
    _require_form_epoch(str(epoch))
    try:
        parsed = initial_orbit_from_mapping(orbit)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Başlangıç yörüngesi: {exc}") from exc
    return str(epoch), asdict(parsed)


def _require_form_epoch(epoch: str) -> None:
    """The epoch edit's range and resolution (``EPOCH_RANGE_UTC``); ``ValueError`` otherwise."""
    try:
        datetime.strptime(epoch.replace("T", " "), _EPOCH_FORMAT)
    except ValueError:
        within = False
    else:
        within = EPOCH_RANGE_UTC[0] <= epoch.replace("T", " ") <= EPOCH_RANGE_UTC[1]
    if not within:
        raise ValueError(f"Epok (UTC): form {EPOCH_RANGE_UTC[0]} ile {EPOCH_RANGE_UTC[1]} arasında, tam saniyeli "
                         f"bir epok alır; {epoch!r} bu aralıkta değil veya saniye kesiri ya da artık saniye içeriyor.")


def orbit_summary(orbit: dict) -> str:
    """One line for the page: frame, a, e and the four angles in degrees."""
    angles = " · ".join(f"{symbol} = {rad_to_deg(orbit[key]):.3f}°" for symbol, key in (
        ("i", "inclination_rad"), ("Ω", "raan_rad"), ("ω", "argp_rad"), ("ν", "true_anomaly_rad")))
    return (f"{orbit['frame']} · a = {m_to_km(orbit['semi_major_axis_m']):.3f} km · "
            f"e = {orbit['eccentricity']:.4f} · {angles}")
