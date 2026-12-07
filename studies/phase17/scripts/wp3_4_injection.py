"""F3 WP3.4 track C: synthetic arc switches and F2s-1's taper detector (pure functions, no kernels).

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json, ``detection_power``.

An arc switch moves the trajectory by ``A w(t) m(t)``: ``w`` is a cosine taper from 0 to 1 over ``L`` seconds
centred at ``t_c`` and ``m`` a free Clohessy-Wiltshire mode (Clohessy & Wiltshire 1960, J. Aerospace Sci.
27(9), 653-658, doi:10.2514/8.8704; Vallado 2013, Fundamentals of Astrodynamics and Applications, 4th ed.,
section 6.8). In the CW frame (x radial, y along-track, z cross-track, mean motion n)

    x'' - 2 n y' - 3 n^2 x = a_x,   y'' + 2 n x' = a_y,   z'' + n^2 z = a_z.

A free mode has a = 0, so the product w m needs

    a_x = w'' m_x + 2 w' m_x' - 2 n w' m_y,
    a_y = w'' m_y + 2 w' m_y' + 2 n w' m_x,
    a_z = w'' m_z + 2 w' m_z'.

That is the acceleration residual a dynamically consistent model sees across the switch. The detector is
F2s-1's (phase_f2s_lola_arc_structure.main_detect), unchanged. Units: m, s, m/s^2.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

import phase_f2s_lola_arc_structure as S

__all__ = ["taper", "mode", "injection", "detect", "detected"]

FloatArray = NDArray[np.float64]


def taper(t: FloatArray, t_c: float, length_s: float) -> tuple[FloatArray, FloatArray, FloatArray]:
    """w, w', w'' of the cosine taper w = (1 - cos(pi (t - t_c + L/2) / L)) / 2 on [t_c - L/2, t_c + L/2]."""
    if length_s <= 0.0:
        raise ValueError(f"taper length must be positive, got {length_s}")
    u = np.clip((np.asarray(t, float) - t_c + 0.5 * length_s) / length_s, 0.0, 1.0)
    inside = (u > 0.0) & (u < 1.0)
    k = np.pi / length_s
    w = 0.5 * (1.0 - np.cos(np.pi * u))
    w1 = np.where(inside, 0.5 * k * np.sin(np.pi * u), 0.0)
    w2 = np.where(inside, 0.5 * k * k * np.cos(np.pi * u), 0.0)
    return w, w1, w2


def mode(t: FloatArray, t_c: float, n: float, kind: str) -> tuple[FloatArray, FloatArray]:
    """Unit free CW mode m and m' (columns x, y, z): N = cross-track (z = cos), INPLANE (x = cos/2, y = -sin)."""
    ph = n * (np.asarray(t, float) - t_c)
    m, md = np.zeros((ph.size, 3)), np.zeros((ph.size, 3))
    if kind == "N":
        m[:, 2], md[:, 2] = np.cos(ph), -n * np.sin(ph)
    elif kind == "INPLANE":
        m[:, 0], md[:, 0] = 0.5 * np.cos(ph), -0.5 * n * np.sin(ph)
        m[:, 1], md[:, 1] = -np.sin(ph), -n * np.cos(ph)
    else:
        raise ValueError(f"mode must be N or INPLANE, got {kind!r}")
    return m, md


def injection(t: FloatArray, t_c: float, length_s: float, amp_m: float, n: float, kind: str) -> FloatArray:
    """Acceleration residual (R, T, N columns, m/s^2) of an arc switch of peak amplitude amp_m."""
    _, w1, w2 = taper(t, t_c, length_s)
    m, md = mode(t, t_c, n, kind)
    a = w2[:, None] * m + 2.0 * w1[:, None] * md
    a[:, 0] -= 2.0 * n * w1 * m[:, 1]
    a[:, 1] += 2.0 * n * w1 * m[:, 0]
    return amp_m * a


def detect(t: FloatArray, a_res: FloatArray, window: int) -> dict:
    """F2s-1's step A decision on an (k, 3) acceleration residual sampled at t, revolution window in samples."""
    mean_rev = S.running_mean(a_res, window)
    env = np.sqrt(S.running_mean(np.sum((a_res - mean_rev) ** 2, axis=1), window))
    med = float(np.median(env))
    raw = S.runs(env > S.ENV_FACTOR * med, t)
    merged: list[list[float]] = []
    for a, b in raw:
        if merged and a - merged[-1][1] < S.MERGE_GAP_S:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    tapers = [x for x in merged if x[1] - x[0] >= S.MIN_TAPER_S]
    lens = [(b - a) / 3600.0 for a, b in tapers]
    gaps = [(tapers[i + 1][0] - tapers[i][0]) / 86400.0 for i in range(len(tapers) - 1)]
    found = bool(tapers) and all(4.0 <= x <= 16.0 for x in lens) and all(1.3 <= g <= 2.7 for g in gaps)
    return dict(found=found, tapers=tapers, envelope_median=med, threshold=S.ENV_FACTOR * med)


def detected(result: dict, t_c: float, length_s: float, margin_s: float = 7200.0) -> bool:
    """FOUND and a taper overlaps [t_c - L/2 - margin, t_c + L/2 + margin] (predeclared)."""
    lo, hi = t_c - 0.5 * length_s - margin_s, t_c + 0.5 * length_s + margin_s
    return bool(result["found"]) and any(a <= hi and b >= lo for a, b in result["tapers"])
