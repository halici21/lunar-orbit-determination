"""WP7.5 / TST-06: lunar_od.constants against the published standards it cites.

Oracles are the defining documents (literal values typed from them), not this
module's own numbers; GM is checked against the SPICE kernel the runtime loads.
CFG-11: every module-level speed-of-light declaration must equal the SI value.
WP7.7: lunar_od.constants.SPEED_OF_LIGHT_M_S is the single source; the remaining
copies sit in protected (byte-frozen) modules and may not grow in number.
"""
from __future__ import annotations

import math

import pytest

import lunar_od.constants as K


def test_si_and_iau_exact_constants():
    assert K.SPEED_OF_LIGHT_M_S == 299_792_458.0          # SI, exact
    assert K.AU_M == 149_597_870_700.0                    # IAU 2012 Resolution B2, exact


def test_iau_2015_b3_nominal_solar_values():
    assert K.R_SUN_M == 695_700_000.0                     # nominal solar radius
    assert K.SOLAR_IRRADIANCE_1AU_W_M2 == 1361.0          # nominal TSI
    assert K.SOLAR_PRESSURE_1AU_N_M2 == pytest.approx(4.5398e-6, rel=1e-4)
    assert K.SOLAR_PRESSURE_1AU_N_M2 == K.SOLAR_IRRADIANCE_1AU_W_M2 / K.SPEED_OF_LIGHT_M_S


def test_earth_j2_is_egm96_unnormalized_c20_with_its_reference_radius():
    c20_bar_egm96 = -0.484165371736e-3                    # EGM96 normalized C(2,0)
    assert K.J2_EARTH_UNNORMALIZED == pytest.approx(-math.sqrt(5.0) * c20_bar_egm96, rel=1e-8)
    assert K.R_EARTH_J2_REF_M == 6_378_136.3              # EGM96 reference radius


def test_moon_radius_is_pck00010_mean_radius():
    assert K.R_MOON_M == 1_737_400.0


def test_moon_j2_and_radius_are_the_propagator_pair():
    from lunar_od import dynamics

    assert dynamics.MOON_J2 == K.J2_MOON_UNNORMALIZED
    assert dynamics.MOON_R_M == K.R_MOON_M


@pytest.mark.parametrize("module, name", [
    ("lunar_od.measurements", "C_LIGHT_MPS"),
    ("lunar_od.media", "C_LIGHT_MPS"),
    ("lunar_od.radiometrics", "C_LIGHT_MPS"),
    ("lunar_od.relativistic_light_time", "C_LIGHT_MPS"),
    ("lunar_od.rf.link_budget", "SPEED_OF_LIGHT_M_S"),
    ("lunar_od.visibility", "_SPEED_OF_LIGHT_MPS"),
])
def test_every_speed_of_light_declaration_agrees(module, name):
    import importlib

    # Exact equality: 299792458 m/s is exact by SI definition and an integer below
    # 2**53, so every float64 copy must be bitwise identical (no tolerance).
    assert getattr(importlib.import_module(module), name) == K.SPEED_OF_LIGHT_M_S


def test_optical_light_time_default_speed_is_the_si_constant():
    import inspect

    from lunar_od.lunar_landmark_optical import optical_one_way_light_time_s

    default = inspect.signature(optical_one_way_light_time_s).parameters["light_speed_mps"].default
    assert default == K.SPEED_OF_LIGHT_M_S                # exact, see above


# WP7.7: modules that still carry a literal speed of light. All are byte-frozen
# (docs/development/path-migration.json or the R2/R3 protection gate), so removing
# the copy needs an owner-authorized re-freeze. New modules import the constant.
_PROTECTED_LITERAL_COPIES = frozenset({
    "constants.py", "lunar_landmark_optical.py", "measurements.py", "media.py",
    "radiometrics.py", "relativistic_light_time.py", "rf/link_budget.py", "visibility.py",
})


def test_no_new_speed_of_light_literal_in_the_package():
    import re
    from pathlib import Path

    package = Path(K.__file__).resolve().parent
    literal = re.compile(r"299_?792_?458")
    found = {path.relative_to(package).as_posix() for path in package.rglob("*.py")
             if literal.search(path.read_text(encoding="utf-8"))}
    assert found == _PROTECTED_LITERAL_COPIES


@pytest.fixture(scope="module")
def spice_pool():
    spice = pytest.importorskip("spiceypy")
    from lunar_od.spice_loader import load_spice_kernels

    try:
        load_spice_kernels()
    except FileNotFoundError as exc:
        pytest.skip(f"SPICE kernels unavailable: {exc}")
    return spice


@pytest.mark.parametrize("index, body", [(0, "MOON"), (1, "EARTH"), (2, "SUN")])
def test_gm_equals_loaded_gm_kernel(spice_pool, index, body):
    """The selected generation's GMs match the furnished GM kernel exactly (km^3/s^2 -> m^3/s^2).

    WP1.2: each ephemeris loads its own GM kernel, and runs take GM from
    ``gravitational_parameters()``; the legacy MU_*_M3S2 names stay gm_de431.
    """
    from lunar_od.ephemeris_generation import gravitational_parameters

    (gm_km3_s2,) = spice_pool.bodvrd(body, "GM", 1)[1]
    assert gravitational_parameters()[index] == pytest.approx(gm_km3_s2 * 1e9, rel=1e-15)
