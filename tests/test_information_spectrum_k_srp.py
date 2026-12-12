"""EU M8 gates G1 and G2 on the Phase 17-HARDEN-D25 K_SRP fixture (two-way range, 1 station, GL1800F 8x8).

G1: the spectrum posterior equals the exact rational covariance (studies/phase17/scripts/phase17_r1cov_core.py,
Fraction arithmetic) within eps * kappa(M), in 6 prior cases. G2: the singular values do not move when K is expressed
in other units or positions in km. Both are limits of the approved EU M8 predeclaration. The fixture needs SPICE and
the GL1800F file and fails, not skips, without them (REQ-SW-003).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("spiceypy")

import lunar_od.estimators as E  # noqa: E402
from lunar_od.information_spectrum import information_spectrum  # noqa: E402
from lunar_od.srp import SRPOptions  # noqa: E402

from tests import test_harden_d25_posterior_dynamics_contract as D25  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "studies" / "phase17" / "scripts"))
from phase17_r1cov_core import exact_cov_to_float, exact_covariance  # noqa: E402

EPS = float(np.finfo(float).eps)
STATE_PRIORS = ((1e3, 1.0), (15e3, 5.0))  # (position m, velocity m/s)
K_PRIORS = (1.0, 0.01, 0.001)  # m^2/kg; 0.01 = K_TRUE


def build_design():
    """Design [H_x0, H_K] (m per state unit, m per m^2/kg) and weights (1/m^2) at the D25 truth."""
    D25.setup_module(None)
    fx = D25._build_fixture()
    aug = E.propagate_state_with_k_sensitivity(fx["t_pass"], fx["x_true0"], *D25._dyn(fx),
                                               srp=SRPOptions(k_srp_m2_per_kg=D25.K_TRUE), **D25.TOL, **fx["harm"],
                                               harmonic_stm_opt_in=True)
    _, hx = E.two_way_range_nominal_and_initial_jacobian(fx["obs"], fx["pg"], aug)
    hk = E._two_way_range_k_srp_column(fx["obs"], aug, hx)
    return np.hstack([hx, hk[:, None]]), E._two_way_range_weight_diagonal(fx["obs"], fx["pg"])


@pytest.fixture(scope="module")
def design():
    return build_design()


def _prior_sd(state, k):
    return np.array([state[0]] * 3 + [state[1]] * 3 + [k])


@pytest.mark.parametrize("state", STATE_PRIORS)
@pytest.mark.parametrize("k_sd", K_PRIORS)
def test_g1_spectrum_posterior_matches_the_exact_covariance(design, state, k_sd):
    h, w = design
    sd = _prior_sd(state, k_sd)
    spectrum = information_spectrum(h, w, np.diag(sd))
    exact = exact_cov_to_float(exact_covariance(h, w, np.diag(1.0 / sd**2))[0])
    limit = EPS * spectrum.condition_number  # G1: first-order SVD least-squares bound (Golub & Van Loan 2013, 5.3)
    diag = np.diag(exact)
    sd_error = np.max(np.abs(np.sqrt(np.diag(spectrum.posterior_covariance) / diag) - 1.0))
    full_error = np.max(np.abs(spectrum.posterior_covariance - exact) / np.sqrt(np.outer(diag, diag)))
    assert sd_error <= limit and full_error <= limit


@pytest.mark.parametrize("state", STATE_PRIORS)
@pytest.mark.parametrize("k_sd", K_PRIORS)
def test_g2_singular_values_do_not_depend_on_units(design, state, k_sd):
    h, w = design
    sd = _prior_sd(state, k_sd)
    reference = information_spectrum(h, w, np.diag(sd)).singular_values
    for units in (np.r_[np.ones(6), 1e-3], np.r_[np.ones(6), 1e3], np.r_[np.full(3, 1e-3), np.ones(4)]):
        rescaled = information_spectrum(h / units, w, np.diag(units * sd)).singular_values
        # G2: 10 n eps (n = 7) covers the relative error of two singular value computations
        np.testing.assert_allclose(rescaled, reference, rtol=10 * 7 * EPS, atol=0.0)
