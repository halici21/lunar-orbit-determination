"""F5 WP5.2 (L2): GRAIL 100x100 spherical-harmonic gravity against SHTOOLS (pyshtools).

Predeclared in ``studies/phase17/configs/wp5_2_external_l2_predeclaration.json`` (gates G_COEF,
G_ACC; owner-approved 2026-12-09). Results as computed: ``studies/phase17/reports/wp5_2_external_l2.md``.

* G_COEF: ``lunar_od.gravity_model_loader`` vs pyshtools' own reader of the same PDS SHADR file
  (GRAIL-L-LGRS-5-RDR-V1.0 products GGGRX_1200A_SHA and JGGRX_1800F_SHA) [grail_pds_shadr].
* G_ACC: the production Pines engines (Python ``gravity_harmonics.spherical_harmonic_acceleration`` and
  the Numba twin ``accelerated.pines_accel_bf_fast``) [pines_1973] vs ``pyshtools.gravmag.
  MakeGravGridPoint`` (classical spherical-gradient evaluation with 4-pi normalized Legendre functions,
  no Condon-Shortley phase) [wieczorek_meschede_2018]. Both receive the same coefficient arrays,
  degrees 2..100; the oracle's degree 0 and 1 are zeroed so it returns the perturbation directly.
  Metric: ||a - a_oracle|| / ||a_oracle||, gate < 1e-12 (programme value). Points: |lat| <= 80 deg
  (beyond that the oracle's own x = sin(lat) input rounding approaches the gate; see the predeclaration);
  near-pole points are a reported diagnostic only (:func:`polar_points`).

Units: SI (m, m/s^2); latitude/longitude in degrees only at the oracle boundary.
pyshtools is imported at module level: a missing oracle is a collection error, never a skip.
"""
from __future__ import annotations

import math

import numpy as np
import pyshtools
import pytest

from lunar_od.accelerated import pines_accel_bf_fast
from lunar_od.gravity_harmonics import spherical_harmonic_acceleration
from lunar_od.gravity_model_loader import load_lunar_gravity_model
from lunar_od.project_paths import gravity_field_path

LMAX = 100
#: G_ACC gate (programme value, vv-program.md WP5.2), on the n >= 2 perturbation.
ACC_REL_LIMIT = 1.0e-12
#: G_COEF: GM and r_ref may differ by the order of the km -> m conversion: 1 ulp relative.
CONST_REL_LIMIT = float(np.finfo(float).eps)
FIELDS = ("GRGM1200A", "GL1800F")
ALTITUDES_KM = (0.0, 10.0, 50.0, 100.0, 1000.0, 5000.0)
LAT_LIMIT_DEG = 80.0
GOLDEN_ANGLE_DEG = 137.50776405003785
FIXED_DIRECTIONS_DEG = ((0.0, 0.0), (0.0, 90.0), (0.0, 180.0), (0.0, -90.0),
                        (45.0, 30.0), (-45.0, 210.0), (80.0, 0.0), (-80.0, 270.0))


def gated_directions() -> list[tuple[float, float]]:
    """G_GRAV directions (lat, lon) in degrees: Fibonacci lattice N = 60 with |lat| <= 80, plus 8 fixed."""
    n = 60
    out = []
    for i in range(n):
        lat = math.degrees(math.asin(1.0 - 2.0 * (i + 0.5) / n))
        if abs(lat) <= LAT_LIMIT_DEG:
            out.append((lat, (i * GOLDEN_ANGLE_DEG) % 360.0))
    return out + list(FIXED_DIRECTIONS_DEG)


def polar_points() -> list[tuple[float, float, float]]:
    """G_GRAV_POLAR (reported, not gated): (h_km, lat, lon)."""
    return [(h, lat, lon) for h in (0.0, 100.0) for lat in (85.0, 89.0, 89.9, -89.9) for lon in (0.0, 123.0)]


def load_field(name: str):
    return load_lunar_gravity_model(gravity_field_path(name), nmax=LMAX, mmax=LMAX, frame="MOON_PA_DE440")


def oracle_cilm(model) -> np.ndarray:
    """pyshtools coefficient array, degrees 2..LMAX only (degree 0 and 1 zeroed)."""
    cilm = np.zeros((2, LMAX + 1, LMAX + 1))
    cilm[0] = model.cbar[: LMAX + 1, : LMAX + 1]
    cilm[1] = model.sbar[: LMAX + 1, : LMAX + 1]
    cilm[:, :2, :] = 0.0
    return cilm


def _unit_vectors(lat_deg: float, lon_deg: float):
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    r_hat = np.array([math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la)])
    theta_hat = np.array([math.sin(la) * math.cos(lo), math.sin(la) * math.sin(lo), -math.cos(la)])
    phi_hat = np.array([-math.sin(lo), math.cos(lo), 0.0])
    return r_hat, theta_hat, phi_hat


def oracle_acceleration(cilm, model, r_m: float, lat_deg: float, lon_deg: float) -> np.ndarray:
    """MakeGravGridPoint (g_r, g_theta, g_phi), theta colatitude (southward), rotated to body-fixed xyz."""
    g = pyshtools.gravmag.MakeGravGridPoint(cilm, model.mu_m3_s2, model.r_ref_m, r_m, lat_deg, lon_deg,
                                            lmax=LMAX, omega=0.0)
    r_hat, theta_hat, phi_hat = _unit_vectors(lat_deg, lon_deg)
    return g[0] * r_hat + g[1] * theta_hat + g[2] * phi_hat


def engine_acceleration(engine: str, model, r_bf: np.ndarray) -> np.ndarray:
    if engine == "python":
        return spherical_harmonic_acceleration(r_bf, model, None)
    return np.asarray(pines_accel_bf_fast(r_bf, model.mu_m3_s2, model.r_ref_m, model.cbar, model.sbar,
                                          LMAX, LMAX))


def relative_errors(engine: str, model, points) -> tuple[np.ndarray, np.ndarray]:
    """Per point (h_km, lat, lon): perturbation-relative and total-field-relative error."""
    cilm = oracle_cilm(model)
    rel, rel_total = [], []
    for h_km, lat, lon in points:
        r_m = model.r_ref_m + h_km * 1.0e3
        r_hat, _, _ = _unit_vectors(lat, lon)
        a_ref = oracle_acceleration(cilm, model, r_m, lat, lon)
        a = engine_acceleration(engine, model, r_m * r_hat)
        a_central = -model.mu_m3_s2 / r_m ** 2 * r_hat
        delta = float(np.linalg.norm(a - a_ref))
        rel.append(delta / float(np.linalg.norm(a_ref)))
        rel_total.append(delta / float(np.linalg.norm(a_ref + a_central)))
    return np.asarray(rel), np.asarray(rel_total)


def gated_points() -> list[tuple[float, float, float]]:
    return [(h, lat, lon) for h in ALTITUDES_KM for lat, lon in gated_directions()]


@pytest.fixture(scope="module")
def models():
    return {name: load_field(name) for name in FIELDS}


def test_gated_point_set_is_as_predeclared():
    dirs = gated_directions()
    assert all(abs(lat) <= LAT_LIMIT_DEG for lat, _ in dirs)
    assert len(gated_points()) == len(ALTITUDES_KM) * len(dirs)


#: G_COEF FAILS as computed (2026-12-09, amendment-log row "WP5.2 (G_COEF)"): the PDS SHADR files have
#: no degree-0 record; lunar_od's loader leaves Cbar_00 = 0 (the engines evaluate n >= 2 only) and
#: pyshtools sets it to 1 (``set_degree0=True``). Every record n = 1..100, GM and r_ref are bit-exact.
#: The predeclared gate (all 0 <= m <= n <= 100) is kept unchanged; the owner decides any amendment.
_G_COEF_XFAIL = pytest.mark.xfail(
    strict=True, reason="G_COEF FAIL as computed: Cbar_00 0 (lunar_od) vs 1 (pyshtools set_degree0); "
                        "the files carry no degree-0 record. amendment-log 2026-12-09 WP5.2 (G_COEF)")


@_G_COEF_XFAIL
@pytest.mark.parametrize("field", FIELDS)
def test_grail_coefficients_vs_pyshtools_reader(models, field):
    model = models[field]
    ref = pyshtools.SHGravCoeffs.from_file(str(gravity_field_path(field)), lmax=LMAX, format="shtools",
                                           header=True, header_units="km", r0_index=0, gm_index=1,
                                           errors=True)
    n = np.arange(LMAX + 1)
    lower = n[:, None] >= n[None, :]                          # 0 <= m <= n <= LMAX
    c_ours, s_ours = model.cbar[: LMAX + 1, : LMAX + 1], model.sbar[: LMAX + 1, : LMAX + 1]
    # Compared over 0 <= m <= n <= LMAX as predeclared, degree 0 included.
    mismatch_c = int(np.count_nonzero((c_ours != ref.coeffs[0]) & lower))
    mismatch_s = int(np.count_nonzero((s_ours != ref.coeffs[1]) & lower))
    # G_COEF: both parse the same decimal strings to the nearest double, so bit-for-bit equality.
    assert mismatch_c == 0 and mismatch_s == 0, f"{field}: {mismatch_c} C and {mismatch_s} S differ"
    # GM and r_ref: 1 ulp relative (km -> m conversion order).
    assert model.mu_m3_s2 == pytest.approx(ref.gm, rel=CONST_REL_LIMIT, abs=0.0)
    assert model.r_ref_m == pytest.approx(ref.r0, rel=CONST_REL_LIMIT, abs=0.0)


@pytest.mark.parametrize("engine", ["python", "numba"])
@pytest.mark.parametrize("field", FIELDS)
def test_grail_100x100_accel_vs_pyshtools(models, field, engine):
    rel, _ = relative_errors(engine, models[field], gated_points())
    worst = int(np.argmax(rel))
    # G_ACC: rel < 1e-12 on the n >= 2 perturbation, the programme value, unchanged.
    assert rel[worst] < ACC_REL_LIMIT, (
        f"{field}/{engine}: max rel {rel[worst]:.3e} at (h_km, lat, lon) = {gated_points()[worst]}")
