"""WP4.11: stressors, consistency labels, scores and decision rules of the stress matrix.

Oracles: closed-form autocorrelation, chi-square quantiles, the closed-form energy and log
scores, a brute-force Monte Carlo of a linear fit and hand-built label tables. No SPICE.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

import wp4_11_filter_stress_matrix as driver
import wp4_11_stress_core as core

SPEC = driver.load_spec()
LIMITS = SPEC["thresholds"]
PAIRS = SPEC["design"]["gated_pairs"]
ERROR = core.per_bound_error(LIMITS, PAIRS)
TRIALS = SPEC["design"]["trials_per_cell"]


def _chi2_sample(scale: float = 1.0) -> np.ndarray:
    """NEES sample with the exact chi-square(6) quantiles: no random draw decides the label."""
    return scale * stats.chi2.ppf((np.arange(TRIALS) + 0.5) / TRIALS, 6)


def _label(nees: np.ndarray, ok: np.ndarray | None = None) -> str:
    ok = np.ones(nees.size, bool) if ok is None else ok
    return core.consistency(nees, ok, LIMITS, ERROR)["label"]


@pytest.mark.parametrize(("scale", "label"), [
    (1.0, "CONSISTENT"), (1.6, "OPTIMISTIC"), (0.6, "PESSIMISTIC"), (1.25, "UNRESOLVED"), (0.8, "UNRESOLVED")])
def test_label_follows_the_predeclared_interval(scale, label):
    assert _label(_chi2_sample(scale)) == label


def test_a_few_diverged_trials_cannot_hide_behind_their_own_spread():
    """25 % of the trials times 1000: the t interval is wide, the exceedance bound decides."""
    nees = _chi2_sample()
    nees[::4] *= 1e3
    out = core.consistency(nees, np.ones(TRIALS, bool), LIMITS, ERROR)
    nees_one = _chi2_sample()
    nees_one[0] = 1e6                                      # one trial alone is not proof of optimism
    assert out["label"] == "OPTIMISTIC" and out["exceedance_lower"] > LIMITS["exceedance_limit"]
    assert _label(nees_one) == "UNRESOLVED"


def test_failed_runs_count_before_every_other_rule():
    ok = np.ones(TRIALS, bool)
    ok[: int(0.05 * TRIALS)] = False
    nees = np.where(ok, _chi2_sample(), np.nan)
    assert _label(nees, ok) != "NOT_ROBUST"                # exactly 5 % is still allowed
    ok[int(0.05 * TRIALS)] = False
    assert _label(nees, ok) == "NOT_ROBUST"


def test_thresholds_have_their_stated_source():
    q95 = stats.chi2.ppf(0.95, 6)
    assert LIMITS["exceedance_limit"] == pytest.approx(stats.chi2.sf(q95 / LIMITS["r_high"], 6), abs=5e-5)  # 4 digits
    cells = SPEC["design"]["estimators"].values()
    assert PAIRS == sum(len(e["cells"]) for e in cells) == 70


def test_gauss_markov_noise_has_unit_variance_and_exponential_correlation():
    """4000 independent sequences; standard error of a correlation is at most 1/sqrt(4000) = 0.016."""
    t = np.array([0.0, 60.0, 120.0, 3000.0, 3060.0])
    station = np.array([3, 3, 3, 3, 4])
    white = np.random.default_rng(1).standard_normal((5, 4000))
    z = core.gauss_markov(white, t, station, 600.0)
    expected = np.exp(-np.abs(t[:, None] - t[None]) / 600.0)
    expected[4, :4] = expected[:4, 4] = 0.0                # another station is independent
    np.testing.assert_allclose(z @ z.T / 4000, expected, atol=0.08)   # 5 standard errors
    order = np.array([4, 2, 0, 3, 1])                      # the row order must not matter
    np.testing.assert_array_equal(core.gauss_markov(white[order], t[order], station[order], 600.0)[0], z[4])


def test_outliers_have_the_stated_rate_and_size():
    white = np.zeros((20000, 4))
    z = core.add_outliers(white, np.random.default_rng(2), 0.02, 20.0)
    assert set(np.unique(z)) == {-20.0, 0.0, 20.0}
    assert np.mean(z != 0.0) == pytest.approx(0.02, abs=5 * np.sqrt(0.02 * 0.98 / z.size))   # 5 standard errors


def test_gap_and_longest_pass():
    t = np.arange(0.0, 601.0, 60.0)
    np.testing.assert_array_equal(np.flatnonzero(core.gap_mask(t, (0.25, 0.75))), [0, 1, 2, 8, 9, 10])
    station = np.array([1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1])
    station[10] = 2
    np.testing.assert_array_equal(core.longest_pass(t, station, 60.0), [3, 4, 5, 6])


def test_expected_nees_matches_a_brute_force_linear_fit():
    rng = np.random.default_rng(3)
    h, c = rng.standard_normal((30, 3)), np.exp(-np.abs(np.subtract.outer(range(30), range(30))) / 8.0)
    j0 = np.diag([0.5, 1.0, 2.0])
    p = np.linalg.inv(h.T @ h + j0)
    noise = rng.standard_normal((200000, 30)) @ np.linalg.cholesky(c).T
    prior = rng.standard_normal((200000, 3)) / np.sqrt(np.diag(j0))
    error = (noise @ h - prior @ j0) @ p                   # x_hat - x for prior mean x - prior
    sample = np.einsum("ij,jk,ik->i", error, np.linalg.inv(p), error)
    expected = core.expected_nees(h, j0, c)
    assert sample.mean() == pytest.approx(expected, abs=5 * sample.std() / np.sqrt(sample.size))
    assert core.expected_nees(h, j0, np.eye(30)) == pytest.approx(3.0, rel=1e-12)    # white noise: the dimension


def test_scores_match_their_closed_forms():
    p = np.array([[4.0, 0.6], [0.6, 0.25]])
    e = np.array([1.0, -0.4])
    nees = float(e @ np.linalg.solve(p, e))
    assert core.log_score(nees, p) == pytest.approx(-stats.multivariate_normal(np.zeros(2), p).logpdf(e), rel=1e-12)
    # scalar Gaussian, error 0: E|X| - E|X - X'|/2 = sigma sqrt(2/pi) (1 - 1/sqrt 2)
    z = np.random.default_rng(4).standard_normal((200000, 1))
    exact = 2.0 * np.sqrt(2.0 / np.pi) * (1.0 - 1.0 / np.sqrt(2.0))
    assert core.energy_score(np.zeros(1), np.array([[4.0]]), z) == pytest.approx(exact, rel=0.02)   # Monte Carlo


def test_noncredibility_gives_the_factor_and_its_sign():
    rng = np.random.default_rng(5)
    root = np.array([[1e3, 0.0], [0.4, 1e-3]])             # badly scaled on purpose
    errors = rng.standard_normal((20000, 2)) @ root.T
    claimed = np.repeat((root @ root.T / 2.0)[None], len(errors), axis=0)
    out = core.noncredibility(errors, claimed)
    assert out["inclination_db"] == pytest.approx(10 * np.log10(2.0), abs=0.15)      # optimistic: positive
    few = core.noncredibility(errors[:2], claimed[:2])     # fewer trials than needed for S
    assert np.isnan(few["nci_db"]) and np.isnan(few["inclination_db"])


@pytest.mark.parametrize(("p", "good"), [
    (np.diag([1e12, 1e-12]), True), (np.diag([1.0, -1e-9]), False),
    (np.array([[1.0, 1.1], [1.1, 1.0]]), False), (np.diag([1.0, np.nan]), False)])
def test_covariance_check_is_scale_free(p, good):
    assert core.is_covariance(p) is good


def _labels(default: str = "CONSISTENT", **changes: str) -> dict[tuple[str, str], str]:
    labels = {(name, cell): default for name, e in SPEC["design"]["estimators"].items() for cell in e["cells"]}
    for key, value in changes.items():
        name, cell = key.rsplit("_", 1)
        assert (name, cell) in labels
        labels[name, cell] = value
    return labels


def test_decisions_are_dropped_supported_and_undecided():
    everything_fine = core.decide(_labels())
    assert everything_fine == {
        "D1_large_prior_work": "dropped", "D2_coloured_noise_work": "dropped",
        "D3_physical_Q_or_adaptive_DMC": "dropped", "D4_robust_default_study": "undecided",
        "D5_bls_damping_default_study": "dropped"}
    bad = core.decide(_labels(
        SRUKF_C2="OPTIMISTIC", SRUKF_C9="OPTIMISTIC", EKF_C9="OPTIMISTIC", SRUKF_C10="OPTIMISTIC",
        SRUKF_DMC_C0="PESSIMISTIC", SRUKF_DMC_C11="OPTIMISTIC", BLS_LM_C2="NOT_ROBUST"))
    assert set(bad.values()) == {"supported"}


def test_invalid_cells_never_decide():
    """A cell that failed its validity control must not support or drop anything."""
    invalid = core.decide(_labels("INVALID"))
    assert set(invalid.values()) == {"undecided"}


def test_every_predeclared_cell_resolves_to_one_complete_configuration():
    cells = driver.resolved_cells(SPEC)
    assert list(cells) == [f"C{i}" for i in range(15)]
    centre = cells["C0"]
    assert centre["prior_sigma_position_m"] == 20 and centre["orbit"] == "O1"
    for name, cell in cells.items():
        changed = {k for k in cell if k != "kind" and cell[k] != centre.get(k)}
        assert changed == set(SPEC["design"]["cells"][name]["changes"]), name
