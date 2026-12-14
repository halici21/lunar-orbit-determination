"""EU M8: prior-whitened information spectrum.

Oracles: the normal-equation posterior ``(H^T W H + P0^-1)^-1`` on well-conditioned random problems (float64 is
reliable there), the eigenvalues ``1 + sigma_i^2`` of the whitened normal matrix, and exact invariance of the singular
values under a rescaling of the parameters.
"""
from __future__ import annotations

import numpy as np
import pytest

from lunar_od.information_spectrum import InformationSpectrumError, information_spectrum

SEED = 20261219  # EU M8 predeclaration


def _problem(m=40, n=5, seed=SEED):
    rng = np.random.default_rng(seed)
    h = rng.standard_normal((m, n)) * np.array([1.0, 1e3, 1e-3, 10.0, 0.1])[:n]  # columns in different units
    w = rng.uniform(0.5, 4.0, m)
    a = rng.standard_normal((n, n))
    lower = np.linalg.cholesky(a @ a.T + n * np.eye(n)) * np.array([2.0, 1e-3, 1e3, 0.1, 10.0])[:n, None]
    return h, w, lower


def _normal_posterior(h, w, lower):
    prior = lower @ lower.T
    return np.linalg.inv(h.T @ (w[:, None] * h) + np.linalg.inv(prior))


def _scaled_rel(a, b):
    return float(np.max(np.abs(a - b) / np.sqrt(np.outer(np.diag(b), np.diag(b)))))


@pytest.mark.parametrize("rows", [40, 3])  # 3 rows: fewer measurements than parameters
def test_posterior_equals_the_normal_equations(rows):
    h, w, lower = _problem(m=rows)
    spectrum = information_spectrum(h, w, lower)
    # whitened condition below 1e3 on this seed: the normal-equation route loses at most cond^2 * eps ~ 1e-10
    assert _scaled_rel(spectrum.posterior_covariance, _normal_posterior(h, w, lower)) < 1e-9
    if rows < 5:
        assert np.all(spectrum.singular_values[rows:] == 0.0) and spectrum.condition_number == np.inf


def test_whitened_normal_matrix_has_eigenvalues_one_plus_sigma_squared():
    h, w, lower = _problem()
    spectrum = information_spectrum(h, w, lower)
    whitened_normal = lower.T @ (h.T @ (w[:, None] * h) + np.linalg.inv(lower @ lower.T)) @ lower
    expected = np.sort(np.linalg.eigvalsh(whitened_normal))[::-1]
    # eigenvalues up to about 1e6 here; round-off of the explicit product about 1e-10 relative
    np.testing.assert_allclose(1.0 + spectrum.singular_values**2, expected, rtol=1e-9)
    assert spectrum.data_dominant_count == int(np.sum(spectrum.singular_values > 1.0))
    np.testing.assert_allclose(spectrum.whitened_directions.T @ spectrum.whitened_directions, np.eye(5), atol=1e-14)


def test_singular_values_do_not_depend_on_parameter_units():
    h, w, lower = _problem()
    units = np.array([1e-3, 1e3, 1.0, 1e5, 1e-5])
    reference = information_spectrum(h, w, lower)
    rescaled = information_spectrum(h / units, w, units[:, None] * lower)
    # each singular value carries a relative error of a few n eps per computation (n = 5)
    np.testing.assert_allclose(rescaled.singular_values, reference.singular_values, rtol=10 * 5 * 2.2e-16)
    np.testing.assert_allclose(rescaled.posterior_to_prior_sd, reference.posterior_to_prior_sd, rtol=1e-12)


def test_a_parameter_without_data_keeps_its_prior():
    h, w, _ = _problem()
    h[:, 2] = 0.0
    lower = np.diag([1.0, 2.0, 3.0, 4.0, 5.0])
    spectrum = information_spectrum(h, w, lower)
    # the data do not touch parameter 2 and the prior is diagonal: its posterior sd equals its prior sd
    assert spectrum.posterior_to_prior_sd[2] == pytest.approx(1.0, abs=1e-14)
    assert spectrum.data_dominant_count == 4


def test_refusals():
    h, w, lower = _problem()
    with pytest.raises(InformationSpectrumError, match="lower triangular"):
        information_spectrum(h, w, lower.T)
    with pytest.raises(InformationSpectrumError, match="lower triangular"):
        information_spectrum(h, w, np.diag([1.0, 0.0, 1.0, 1.0, 1.0]))
    with pytest.raises(InformationSpectrumError, match="positive"):
        information_spectrum(h, -w, lower)
    with pytest.raises(InformationSpectrumError, match="finite"):
        information_spectrum(np.where(h == h[0, 0], np.nan, h), w, lower)
    with pytest.raises(InformationSpectrumError, match="need design"):
        information_spectrum(h, w[:-1], lower)
