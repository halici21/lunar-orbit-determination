"""Round-off monitor of a Kalman run: closed forms, exact rational covariance updates, and the filter adapters."""
from fractions import Fraction

import numpy as np
import pytest

import lunar_od.ekf as ekf
from lunar_od.filters import (
    SquareRootUKFState, UKFAdaptiveConfig, UnscentedTransformConfig, _sigma_points_from_sqrt, run_lunar_ukf,
    square_root_ukf_predict, square_root_ukf_update,
)
from lunar_od.kalman_conditioning import (
    ConditioningError, ekf_conditioning, kalman_conditioning, prediction_loss, ukf_conditioning, update_loss,
)
from tests.test_ekf_smoother import MU_MOON, _add_noise, _arc, _earth, _sun

EPS = 2.0**-52


def test_prediction_loss_closed_form():
    # a 2 x 2 correlation c gives (P^-1)_ii P_ii = 1 / (1 - c^2), in any units
    c = 0.999
    scale = np.diag([1e3, 1e-4])
    p = scale @ np.array([[1.0, c], [c, 1.0]]) @ scale
    # round-off of 1 - c^2 = 2e-3 in the Cholesky factor
    np.testing.assert_allclose(prediction_loss([p, np.diag([4.0, 9.0])]), [EPS / (1.0 - c**2), EPS], rtol=1e-12)
    singular, indefinite, negative = np.ones((2, 2)), np.array([[1.0, 2.0], [2.0, 1.0]]), np.diag([1.0, -1.0])
    np.testing.assert_array_equal(prediction_loss([singular, indefinite, negative]), [np.inf] * 3)


def test_update_loss_is_the_largest_variance_reduction():
    # scalar: S / R = 1 + P / R
    np.testing.assert_allclose(update_loss([[[10.0]]], [[[0.5]]]), [20.0 * EPS], rtol=1e-14)  # round-off
    rng = np.random.default_rng(1)
    a = rng.normal(size=(4, 4))
    p, h, r = a @ a.T + np.eye(4), rng.normal(size=(2, 4)), np.array([[0.02, 0.005], [0.005, 0.01]])
    s = h @ p @ h.T + r
    updated = np.linalg.inv(np.linalg.inv(p) + h.T @ np.linalg.solve(r, h))
    reduction = np.max(np.linalg.eigvals(p @ np.linalg.inv(updated)).real)
    # round-off of inverses with condition numbers below 1e4
    np.testing.assert_allclose(update_loss([s], [r]), [EPS * reduction], rtol=1e-10)


def test_running_maximum_and_rejected_updates():
    r = np.array([np.eye(1)] * 3)
    s = np.array([[[1e6]], [[1e3]], [[1e17]]])
    downdate = kalman_conditioning(s, r, tolerance=1e-12)
    np.testing.assert_allclose(downdate.loss_estimate, EPS * np.array([1e6, 1e6, 1e17]), rtol=1e-12)  # round-off
    assert downdate.form == "downdate" and downdate.predicted_loss is None and downdate.updated_loss is None
    assert downdate.degraded_steps == (0, 1, 2)
    gated = kalman_conditioning(s, r, accepted=[True, True, False])
    assert gated.degraded_steps == () and gated.update_loss[2] == EPS


def test_joseph_estimate_reads_both_covariances_and_not_the_innovation():
    good, bad = np.eye(2), np.array([[1.0, 1.0 - 1e-13], [1.0 - 1e-13, 1.0]])  # eps / (1 - c^2) = 1e-3
    s = np.array([1e17 * np.eye(2)] * 3)  # eps rho = 22: S no longer holds R, but P- and P+ are accurate
    r = np.array([np.eye(2)] * 3)
    assert kalman_conditioning(s, r, [good] * 3, [good] * 3).degraded_steps == ()
    in_updated = kalman_conditioning(s, r, [good] * 3, [good, bad, good])
    in_predicted = kalman_conditioning(s, r, [good, bad, good], [good] * 3)
    assert in_updated.form == "joseph" and in_updated.degraded_steps == in_predicted.degraded_steps == (1, 2)
    np.testing.assert_array_equal(in_updated.updated_loss, in_predicted.predicted_loss)
    last = kalman_conditioning(s, r, [good] * 3, [good, good, bad])
    assert last.degraded_steps == (2,)  # the loss of the last update is seen


def test_qr_estimate_reads_the_updated_covariance_and_the_square_root_of_rho():
    good, bad = np.eye(2), np.array([[1.0, 1.0 - 1e-13], [1.0 - 1e-13, 1.0]])  # eps / (1 - c^2) = 1e-3
    s, r = np.array([1e20 * np.eye(2)] * 3), np.array([np.eye(2)] * 3)  # eps rho = 2.2e4, eps sqrt(rho) = 2.2e-6
    qr = kalman_conditioning(s, r, None, [good] * 3, covariance_update="qr")
    assert qr.form == "qr" and qr.predicted_loss is None
    np.testing.assert_array_equal(qr.updated_loss, prediction_loss([good] * 3))
    np.testing.assert_allclose(qr.loss_estimate, EPS * 1e10, rtol=1e-12)  # round-off of the eigenvalue
    assert qr.degraded_steps == () and kalman_conditioning(s, r).degraded_steps == (0, 1, 2)
    assert kalman_conditioning(s, r, None, [good, bad, good], covariance_update="qr").degraded_steps == (1, 2)
    # eps sqrt(rho) = 2.2e-2 in the accepted first update; the rejected ones hold eps and the running maximum
    rejected = kalman_conditioning(s * 1e8, r, None, [good] * 3, accepted=[True, False, False], covariance_update="qr")
    assert rejected.degraded_steps == (0, 1, 2) and rejected.update_loss[1] == EPS


def test_qr_form_refuses_the_wrong_covariances():
    good = np.array([np.eye(2)] * 2)
    with pytest.raises(ConditioningError, match="no predicted_covariances"):
        kalman_conditioning(good, good, good, good, covariance_update="qr")
    with pytest.raises(ConditioningError, match="takes updated_covariances"):
        kalman_conditioning(good, good, covariance_update="qr")
    with pytest.raises(ConditioningError, match="one matrix per update"):
        kalman_conditioning(good, good, None, good[:1], covariance_update="qr")
    with pytest.raises(ConditioningError, match="'downdate' or 'qr'"):
        kalman_conditioning(good, good, covariance_update="joseph")


def test_malformed_histories_raise():
    good = np.array([np.eye(2)] * 2)
    with pytest.raises(ConditioningError, match="N x n x n"):
        prediction_loss(np.eye(2))
    with pytest.raises(ConditioningError, match="expected"):
        update_loss(good, good[:1])
    with pytest.raises(ConditioningError, match="not finite"):
        update_loss(good * np.nan, good)
    with pytest.raises(ConditioningError, match="positive definite"):
        update_loss(good, -good)
    with pytest.raises(ConditioningError, match="one matrix per update"):
        kalman_conditioning(good, good, good, good[:1])
    with pytest.raises(ConditioningError, match="needs both"):
        kalman_conditioning(good, good, good)
    with pytest.raises(ConditioningError, match="needs both"):
        kalman_conditioning(good, good, updated_covariances=good)
    with pytest.raises(ConditioningError, match="one entry per"):
        kalman_conditioning(good, good, accepted=[True])
    with pytest.raises(ConditioningError, match="tolerance"):
        kalman_conditioning(good, good, tolerance=0.0)


# ---------------------------------------------------------------------------------------------------------
# Production updates against exact rational arithmetic: a float64 is an exact Fraction
# ---------------------------------------------------------------------------------------------------------


def _exact_update(p, h, r):
    """Exact posterior covariance of one scalar measurement."""
    p = [[Fraction(float(v)) for v in row] for row in p]
    h, n = [Fraction(float(v)) for v in h], len(p)
    ph = [sum(p[i][j] * h[j] for j in range(n)) for i in range(n)]
    s = sum(h[i] * ph[i] for i in range(n)) + Fraction(float(r))
    return [[p[i][j] - ph[i] * ph[j] / s for j in range(n)] for i in range(n)]


def _relative_variance_error(p, exact, direction):
    d = [Fraction(v) for v in direction]
    n = range(len(d))
    reference = sum(d[i] * exact[i][j] * d[j] for i in n for j in n)
    return abs(float((sum(d[i] * Fraction(float(p[i, j])) * d[j] for i in n for j in n) - reference) / reference))


def _updated(p0, h, r):
    """Covariance after one Joseph and one square-root downdate update, with the matching monitor results."""
    h_m, r_m, x = h[None, :], np.array([[r]]), np.zeros(2)
    _, p_joseph, diag = ekf.ekf_update(x, p0, [0.0], [0.0], h_m, r_m)
    config = UnscentedTransformConfig(point_rule="cubature3")
    predicted, points, wm, wc = square_root_ukf_predict(
        SquareRootUKFState(x, np.linalg.cholesky(p0)), lambda v: v.copy(), config=config)
    state, diag_sr = square_root_ukf_update(predicted, points, wm, wc, [0.0], lambda v: h_m @ v, r_m, config=config)
    return ((p_joseph, kalman_conditioning([diag.innovation_covariance], [r_m], [p0], [p_joseph])),
            (state.p, kalman_conditioning([diag_sr.innovation_covariance], [r_m])))


@pytest.mark.parametrize(("sigma0", "flagged"), [(1e2, False), (1e7, True)])
def test_downdate_loss_against_exact_arithmetic(sigma0, flagged):
    # measured along h with R = 1: the variance along h falls by 1 + sigma0^2 |h|^2, here 1e4 or 1e14
    h, p0 = np.array([0.6, 0.8]), np.diag([sigma0**2, sigma0**2])
    exact = _exact_update(p0, h, 1.0)
    (p_joseph, joseph), (p_sr, downdate) = _updated(p0, h, 1.0)
    error = _relative_variance_error(p_sr, exact, (0.6, 0.8))
    assert bool(downdate.degraded_steps) is flagged
    if flagged:
        # the estimate is an order of magnitude: factor 30 is wider than the 0.15 .. 5.0 of the EU M7 pilot
        assert downdate.loss_estimate[0] / 30.0 < error < 30.0 * downdate.loss_estimate[0]
    else:
        assert error < 30.0 * downdate.loss_estimate[0]
    # EU M7 read P- only and missed this loss of 3e-4 in the last update
    assert bool(_relative_variance_error(p_joseph, exact, (0.6, 0.8)) > 1e-4) is flagged
    assert bool(joseph.degraded_steps) is flagged


def _exact_vector_update(lower, h, r):
    """Exact ``P- - P- H^T S^-1 H P-`` for ``P- = lower lower^T`` (Gauss-Jordan on ``S``)."""
    n, m = lower.shape[0], h.shape[0]
    lo, hh, rr = ([[Fraction(float(v)) for v in row] for row in a] for a in (lower, h, r))
    p = [[sum(lo[i][k] * lo[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    ph = [[sum(p[i][k] * hh[j][k] for k in range(n)) for j in range(m)] for i in range(n)]
    rows = [[sum(hh[i][k] * ph[k][j] for k in range(n)) + rr[i][j] for j in range(m)] + [ph[j][i] for j in range(n)]
            for i in range(m)]
    for c in range(m):
        rows[c] = [v / rows[c][c] for v in rows[c]]
        for i in range(m):
            if i != c:
                rows[i] = [a - rows[i][c] * b for a, b in zip(rows[i], rows[c])]
    return [[p[i][j] - sum(ph[i][k] * rows[k][m + j] for k in range(m)) for j in range(n)] for i in range(n)]


def _largest_relative_variance_error(p, exact):
    """Largest |relative variance error| of ``p`` over all directions; the difference is formed exactly."""
    n = len(exact)
    difference = np.array([[float(Fraction(float(p[i, j])) - exact[i][j]) for j in range(n)] for i in range(n)])
    root = np.linalg.cholesky(np.array([[float(v) for v in row] for row in exact]))
    whitened = np.linalg.solve(root, np.linalg.solve(root, difference).T)
    return float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (whitened + whitened.T)))))


@pytest.mark.parametrize(("sigma_r", "r_variance"), [(1e3, 1.0), (1e6, 1e-6), (7e6, 1e-6), (1e7, 1e-10), (1e5, 1e-12)])
def test_qr_loss_against_exact_arithmetic(sigma_r, r_variance):
    # position update of a correlated six-state prior; rho = 1 + sigma_r^2 / r reaches 1e34
    rng = np.random.default_rng(3)
    lower = np.diag([sigma_r] * 3 + [1e-3 * sigma_r] * 3) @ (np.tril(0.3 * rng.normal(size=(6, 6)), -1) + np.eye(6))
    h, r = np.hstack([np.eye(3), np.zeros((3, 3))]), r_variance * np.eye(3)
    exact = _exact_vector_update(lower, h, r)
    errors, reports = {}, {}
    for form in ("qr", "downdate"):
        config = UnscentedTransformConfig(point_rule="cubature3", covariance_update=form)
        points, wm, wc = _sigma_points_from_sqrt(np.zeros(6), lower, config)
        state, diag = square_root_ukf_update(SquareRootUKFState(np.zeros(6), lower), points, wm, wc, np.zeros(3),
                                             lambda v: h @ v, r, config=config)
        errors[form] = _largest_relative_variance_error(state.p, exact)
        reports[form] = kalman_conditioning([diag.innovation_covariance], [r], None,
                                            [state.p] if form == "qr" else None, covariance_update=form)
    # an order of magnitude, as for the downdate above: measured 0.52 .. 3.1 in these five cases
    estimate = reports["qr"].loss_estimate[0]
    assert estimate / 30.0 < errors["qr"] < 30.0 * estimate
    if sigma_r**2 / r_variance > 1e10:
        # the downdate estimate would flag what the QR update did not lose
        assert errors["downdate"] > 1e3 * errors["qr"] and reports["downdate"].loss_estimate[0] > 1e3 * estimate


# ---------------------------------------------------------------------------------------------------------
# Adapters
# ---------------------------------------------------------------------------------------------------------


def _lunar_arguments(measurement_type, sigma0=200.0):
    x0, t, _, geo, clean = _arc(measurement_type)
    rng = np.random.default_rng(1)
    p0 = np.diag([sigma0**2] * 3 + [(1e-3 * sigma0) ** 2] * 3)
    guess = x0 + rng.multivariate_normal(np.zeros(6), p0)
    obs = _add_noise(clean, measurement_type, rng)[::-1]  # reversed: the filters sort, so obs_indices matter
    return t, obs, guess, p0, geo, MU_MOON, 0.0, 0.0, _earth, _sun


@pytest.mark.parametrize("measurement_type", ["position", "range_rate"])
def test_adapters_rebuild_the_noise_of_the_run(monkeypatch, measurement_type):
    args = _lunar_arguments(measurement_type)
    captured = []
    original = ekf.ekf_update

    def spy(x, p, z, z_pred, h, r, **kwargs):
        captured.append((np.asarray(h) @ p @ np.asarray(h).T, np.asarray(r)))
        return original(x, p, z, z_pred, h, r, **kwargs)

    monkeypatch.setattr(ekf, "ekf_update", spy)
    result = ekf.run_lunar_ekf(*args)
    report = ekf_conditioning(result, args[1], args[4])
    hph, r = (np.array(v) for v in zip(*captured))
    # S = H P- H^T + R: round-off of the sum
    np.testing.assert_allclose(result.innovation_covariances - r, hph, rtol=0, atol=1e-9 * np.max(np.abs(hph)))
    np.testing.assert_allclose(report.update_loss, update_loss(hph + r, r), rtol=1e-9)
    np.testing.assert_array_equal(report.predicted_loss, prediction_loss(result.predicted_covariances))
    np.testing.assert_array_equal(report.updated_loss, prediction_loss(result.covariances))
    ukf = run_lunar_ukf(*args)
    ukf_report = ukf_conditioning(ukf, args[1], args[4])
    # same arc, prior and noise: the two filters reduce the variances by nearly the same factors
    np.testing.assert_allclose(ukf_report.update_loss[0], report.update_loss[0], rtol=0.05)
    assert np.all(ukf_report.update_loss >= EPS * (1.0 - 1e-9))  # S - R is positive semidefinite
    assert report.degraded_steps == () and ukf_report.degraded_steps == ()


@pytest.mark.parametrize("measurement_type", ["position", "range_rate"])
def test_ukf_adapter_takes_the_update_form_from_the_config(measurement_type):
    args = _lunar_arguments(measurement_type)
    config = UnscentedTransformConfig(covariance_update="qr")
    result = run_lunar_ukf(*args, config=config)
    report = ukf_conditioning(result, args[1], args[4], config=config)
    assert report.form == "qr" and report.predicted_loss is None
    np.testing.assert_array_equal(report.updated_loss, prediction_loss(result.covariances))
    expected = np.maximum.accumulate(np.maximum(report.updated_loss, np.sqrt(EPS * report.update_loss)))
    np.testing.assert_array_equal(report.loss_estimate, expected)
    # without its config the run is judged as a downdate run, from the same update_loss
    downdate = ukf_conditioning(result, args[1], args[4])
    assert downdate.form == "downdate"
    np.testing.assert_array_equal(downdate.update_loss, report.update_loss)
    assert report.degraded_steps == () and downdate.degraded_steps == ()


def test_large_prior_is_flagged_in_the_square_root_filter_run():
    args = _lunar_arguments("range_rate", sigma0=1e6)
    s = np.array([np.eye(4) * 1e12])
    result = run_lunar_ukf(*_lunar_arguments("range_rate"))
    object.__setattr__(result, "innovation_covariances", np.repeat(s, result.t_update_s.size, axis=0))
    assert ukf_conditioning(result, args[1], args[4]).degraded_steps == tuple(range(result.t_update_s.size))


@pytest.mark.parametrize(("adaptive", "message"), [
    (UKFAdaptiveConfig(robust_measurement_update=True), "adaptive or robust"),
    (UKFAdaptiveConfig(adaptive_measurement_noise=True), "adaptive or robust"),
    (UKFAdaptiveConfig(component_nis_gate=1e-3), "component gate"),
])
def test_runs_without_a_stored_effective_noise_are_refused(adaptive, message):
    args = _lunar_arguments("position")
    result = run_lunar_ukf(*args, adaptive_config=adaptive)
    with pytest.raises(ConditioningError, match=message):
        ukf_conditioning(result, args[1], args[4])


def test_rejected_updates_and_unknown_measurement_type():
    args = _lunar_arguments("position")
    result = run_lunar_ukf(*args, adaptive_config=UKFAdaptiveConfig(nis_gate=1e-9))
    assert not np.any(result.accepted_updates)
    np.testing.assert_array_equal(ukf_conditioning(result, args[1], args[4]).update_loss, EPS)
    with pytest.raises(ConditioningError, match="measurement_type"):
        ukf_conditioning(result, args[1], args[4], measurement_type="two_way_range")
