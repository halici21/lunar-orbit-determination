"""F5 WP5.5: the format-neutral A1 discontinuity detector (src/lunar_od/doppler_screening.py).

Oracle: analytic. Interval means of a cubic range rate are reproduced exactly by the interval-mean cubic fit,
so a clean cubic stream has deviations at round-off level and no flag; a step added to one interval is flagged
with its own size. ``tests/test_utdf.py`` keeps the UTDF behaviour (the detector moved, unchanged).
"""
from __future__ import annotations

import numpy as np
from numpy.testing import assert_allclose

from lunar_od.doppler_screening import flag_rate_discontinuities, mean_design


def _cubic_means(ta, tb):
    coef = np.array([1200.0, -3.0, 0.4, 0.05])   # r(t) = sum c_p (t/60)^p [m/s]
    return mean_design(np.asarray(ta), np.asarray(tb), 0.0) @ coef


def test_clean_cubic_has_no_flag_and_tiny_deviations():
    ta = np.arange(0.0, 300.0, 10.0)
    tb = ta + 10.0
    flagged, dev = flag_rate_discontinuities(ta, tb, _cubic_means(ta, tb), [True] * len(ta), threshold=0.020,
                                             window=4, min_neighbours=6)
    assert flagged == {}
    # 1e-9 m/s: lstsq round-off on values of ~1e3 m/s (float64 eps x condition number of the 8x4 design)
    assert_allclose(list(dev.values()), 0.0, atol=1e-9)
    # the first and last two intervals have fewer than 6 neighbours within 4 on each side: not tested
    assert sorted(dev) == list(range(2, len(ta) - 2))


def test_one_step_is_flagged_with_its_size_and_runs_split_on_unclean_entries():
    ta = np.arange(0.0, 300.0, 10.0)
    tb = ta + 10.0
    y = _cubic_means(ta, tb)
    y[12] += 0.05
    clean = [True] * len(ta)
    clean[25] = False
    flagged, dev = flag_rate_discontinuities(ta, tb, y, clean, threshold=0.020, window=4, min_neighbours=6)
    assert list(flagged) == [12]
    # 1e-9 m/s: same round-off budget as above; the neighbours' fit no longer contains the step
    assert_allclose(flagged[12], 0.05, atol=1e-9)
    assert 25 not in dev and 12 not in dev
    # entries 26..29 form a run of 4 < min_neighbours + 1, so none of them is tested
    assert not any(j in dev for j in range(26, 30))
