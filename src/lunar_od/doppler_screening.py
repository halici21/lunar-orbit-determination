"""Format-neutral counted-Doppler discontinuity screening (detector A1).

F5 WP5.6 (amendment A1, ``studies/phase17/configs/wp5_6_utdf_hardening_predeclaration.json``) introduced the
detector for UTDF counts in :mod:`lunar_od.utdf`; F5 WP5.5 moves it here unchanged so the TRK-2-34 Doppler of
:mod:`lunar_od.tnf_doppler` is screened by the same code. Times are seconds (any common origin), values are
interval-mean range rates in m/s.

Within a run of consecutive clean intervals, an interval whose value deviates by more than ``threshold``
from a least-squares cubic fitted, as interval means, to up to ``window`` clean neighbours on each side (at
least ``min_neighbours``) and averaged over its own span is flagged; the largest deviation is flagged first
and removed before the deviations are recomputed.
"""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray

__all__ = ["mean_design", "flag_rate_discontinuities"]


def mean_design(ta: NDArray[np.float64], tb: NDArray[np.float64], mid: float, scale_s: float = 60.0,
                degree: int = 3) -> NDArray[np.float64]:
    """Rows: the mean of t^p (t = (time - mid) / scale_s) over each span [ta, tb], p = 0..degree."""
    a, b = (ta - mid) / scale_s, (tb - mid) / scale_s
    return np.column_stack([(b ** (p + 1) - a ** (p + 1)) / ((p + 1) * (b - a)) for p in range(degree + 1)])


def _runs(clean: Sequence[bool]) -> list[list[int]]:
    runs: list[list[int]] = []
    cur: list[int] = []
    for j, ok in enumerate(clean):
        if ok:
            cur.append(j)
        elif cur:
            runs.append(cur)
            cur = []
    if cur:
        runs.append(cur)
    return runs


def _screen_run(ta: NDArray[np.float64], tb: NDArray[np.float64], y: NDArray[np.float64], threshold: float,
                window: int, min_neighbours: int) -> tuple[dict[int, float], dict[int, float]]:
    """(flagged, deviations) of one run, keyed by the position inside the run."""
    active = list(range(len(y)))
    dev: dict[int, float] = {}
    flagged: dict[int, float] = {}
    while True:
        best, best_d = None, 0.0
        for p, q in enumerate(active):
            nb = active[max(0, p - window):p] + active[p + 1:p + 1 + window]
            if len(nb) < min_neighbours:
                dev.pop(q, None)
                continue
            # each value is the average of the instantaneous range rate over its span, so the cubic is
            # fitted to and evaluated as interval means (WP5.6 amendment A1: a point fit at the mid-times
            # mistakes the third-derivative term T^2/24 of a long interval for a jump)
            mid = 0.5 * (ta[q] + tb[q])
            coef = np.linalg.lstsq(mean_design(ta[nb], tb[nb], mid), y[nb], rcond=None)[0]
            d = float(y[q] - (mean_design(ta[[q]], tb[[q]], mid) @ coef)[0])
            dev[q] = d
            if abs(d) > threshold and abs(d) > abs(best_d):
                best, best_d = q, d
        if best is None:
            return flagged, dev
        flagged[best] = best_d
        dev.pop(best, None)
        active.remove(best)


def flag_rate_discontinuities(t_start_s: Sequence[float], t_end_s: Sequence[float], values: Sequence[float],
                              clean: Sequence[bool], *, threshold: float, window: int,
                              min_neighbours: int) -> tuple[dict[int, float], dict[int, float]]:
    """Detector A1 over a time-ordered interval list.

    Returns ``(flagged, deviations)``: index -> deviation [m/s] of every flagged interval, and of every
    remaining clean interval that had enough neighbours to be tested. Entries with ``clean`` False split the
    list into runs and are never tested.
    """
    if not (len(t_start_s) == len(t_end_s) == len(values) == len(clean)):
        raise ValueError("flag_rate_discontinuities needs equally long inputs.")
    if window < 1 or min_neighbours < 1:
        raise ValueError("window and min_neighbours must be positive.")
    flagged: dict[int, float] = {}
    dev: dict[int, float] = {}
    for run in _runs(clean):
        ta = np.array([float(t_start_s[j]) for j in run])
        tb = np.array([float(t_end_s[j]) for j in run])
        y = np.array([float(values[j]) for j in run])
        f_run, d_run = _screen_run(ta, tb, y, threshold, window, min_neighbours)
        flagged.update({run[q]: d for q, d in f_run.items()})
        dev.update({run[q]: d for q, d in d_run.items()})
    return flagged, dev
