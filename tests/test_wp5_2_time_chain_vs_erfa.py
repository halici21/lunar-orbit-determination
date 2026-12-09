"""F5 WP5.2 (L2): the production UTC -> TAI -> TT -> TDB chain against ERFA (pyerfa) and SPICE.

Predeclared in ``studies/phase17/configs/wp5_2_external_l2_predeclaration.json`` (gates T_LEAP,
T_CHAIN, T_SPICE_TT; owner-approved 2026-12-09). Grid G_TIME: every 7 days 1972-01-01 .. 2050-12-31
plus seven tags around each of the 27 leap seconds of naif0012. Results as computed:
``studies/phase17/reports/wp5_2_external_l2.md``.

Oracles:

* ERFA 2.0.1 (pyerfa 2.0.1.5): eraDat, eraDtf2d, eraUtctai, eraTaitt, eraDtdb, eraTttdb
  [sofa_time_scales, erfa_2_0_1]; TDB - TT is the Fairhead-Bretagnon series [fairhead_bretagnon_1990].
  The production ``station_time.dtdb`` is a port of the same ERFA C source, so T_CHAIN checks the
  port's fidelity and the independently coded leap-second table, calendar and two-part day handling;
  it is not an independent test of the TDB - TT series itself.
* SPICE (``str2et`` + ``unitim``, naif0012.tls) [naif_time_required_reading] for TT.

Units: seconds (SI); epochs in seconds past J2000 (2000-01-01T12:00), the time scale named per variable.
pyerfa and SPICE are imported at module level: a missing oracle is a collection error, never a skip.
"""
from __future__ import annotations

import datetime as _dt
import math
import warnings

import erfa
import numpy as np
import pytest
import spiceypy as spice

from lunar_od import station_time as S
from lunar_od.dsn_stations import EPOCH_ET_S, dsn_station_itrf93
from lunar_od.spice_loader import load_spice_kernels

#: T_CHAIN gate (programme value, vv-program.md WP5.2): 1 ns.
CHAIN_LIMIT_S = 1.0e-9
#: T_SPICE_TT gate: SPICE carries ET as one float64; 1 ulp at |ET| = 1.6e9 s (2050) is 2.4e-7 s,
#: so 1 us = 4 ulp covers str2et rounding plus the TDB -> TDT inversion (predeclaration).
SPICE_TT_LIMIT_S = 1.0e-6
J2000_JD = 2451545.0
DAY_S = 86400.0
SITES = ("DSS-14", "DSS-43", "DSS-63")


def _tag(day: _dt.date, hh: int, mm: int, ss: float) -> tuple[int, int, int, int, int, float]:
    return day.year, day.month, day.day, hh, mm, ss


def _iso(tag) -> str:
    y, mo, d, hh, mm, ss = tag
    return f"{y:04d}-{mo:02d}-{d:02d}T{hh:02d}:{mm:02d}:{ss:09.6f}"


def leap_second_days() -> list[_dt.date]:
    """The UTC days that end in a positive leap second, from naif0012's DELTET/DELTA_AT steps."""
    values = np.asarray(spice.gdpool("DELTET/DELTA_AT", 0, 400), dtype=float)
    epochs = values[1::2]                     # formal UTC calendar seconds past J2000 of each step
    j2000 = _dt.datetime(2000, 1, 1, 12)
    days = []
    for e in epochs[1:]:                      # the first entry is 1972-01-01 (start of integral TAI - UTC)
        step = j2000 + _dt.timedelta(seconds=float(e))
        days.append((step - _dt.timedelta(days=1)).date())
    return days


def time_grid() -> list[tuple[int, int, int, int, int, float]]:
    """Grid G_TIME of the predeclaration, as (y, m, d, hh, mm, ss) UTC tags."""
    tags = []
    start, end = _dt.date(1972, 1, 1), _dt.date(2050, 12, 31)
    k = 0
    while start + _dt.timedelta(days=7 * k) <= end:
        sod = round((k * 3637.123456) % DAY_S, 6)
        hh, rem = divmod(sod, 3600.0)
        mm, ss = divmod(rem, 60.0)
        tags.append(_tag(start + _dt.timedelta(days=7 * k), int(hh), int(mm), round(ss, 6)))
        k += 1
    for day in leap_second_days():
        nxt = day + _dt.timedelta(days=1)
        tags += [_tag(day, 23, 59, 59.0), _tag(day, 23, 59, 59.999), _tag(day, 23, 59, 60.0),
                 _tag(day, 23, 59, 60.5), _tag(day, 23, 59, 60.999),
                 _tag(nxt, 0, 0, 0.0), _tag(nxt, 0, 0, 0.001)]
    tags += [_tag(start, 0, 0, 0.0), _tag(end, 23, 59, 59.999)]
    return tags


def _erfa_chain(tags, site: S.Site | None):
    """ERFA two-part (TT, TDB) Julian dates for the tags; ErfaWarning (dubious year) is counted."""
    y, mo, d, hh, mm = (np.array([t[i] for t in tags]) for i in range(5))
    ss = np.array([t[5] for t in tags], dtype=float)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", erfa.ErfaWarning)
        u1, u2 = erfa.dtf2d("UTC", y, mo, d, hh, mm, ss)
        a1, a2 = erfa.utctai(u1, u2)
        t1, t2 = erfa.taitt(a1, a2)
    elong, u_km, v_km = (0.0, 0.0, 0.0) if site is None else (site.elong_rad, site.u_km, site.v_km)
    dtr = erfa.dtdb(t1, t2, u2, elong, u_km, v_km)       # ut = ERFA's own UTC fraction of the day
    b1, b2 = erfa.tttdb(t1, t2, dtr)
    return (t1, t2), (b1, b2), len(caught)


def _et0(tag) -> float:
    """UTC-calendar midnight of the tag's day in seconds past J2000 (exact in float64)."""
    return (S._mjd(tag[0], tag[1], tag[2]) - 51544.5) * DAY_S


def chain_differences(tags, site_name: str | None) -> np.ndarray:
    """T_CHAIN: station_time minus ERFA TDB, seconds, per tag."""
    site = None if site_name is None else S.Site.from_itrf_m(dsn_station_itrf93(site_name, EPOCH_ET_S)[0])
    _, (b1, b2), _ = _erfa_chain(tags, site)
    out = np.empty(len(tags))
    for i, tag in enumerate(tags):
        et0 = _et0(tag)
        measured = float(S.utc_to_tdb_seconds([_iso(tag)], et0, site)[0])
        expected = ((b1[i] - J2000_JD) * DAY_S - et0) + b2[i] * DAY_S
        out[i] = measured - expected
    return out


def leap_differences(tags) -> tuple[np.ndarray, int]:
    """T_LEAP: station_time.tai_minus_utc minus erfa.dat per tag (s), and the ErfaWarning count.

    A tag inside a leap second (23:59:60.x) is read on its own day, as the chain uses it."""
    y, mo, d = (np.array([t[i] for t in tags]) for i in range(3))
    sod = np.array([min(t[3] * 3600.0 + t[4] * 60.0 + t[5], DAY_S - 1.0) for t in tags])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", erfa.ErfaWarning)
        dat = erfa.dat(y, mo, d, sod / DAY_S)
    calendar_s = np.array([_et0(t) for t in tags]) + sod
    return S.tai_minus_utc(calendar_s) - dat, len(caught)


def spice_tt_differences(tags) -> np.ndarray:
    """T_SPICE_TT: SPICE TT (str2et + unitim) minus ERFA TT, seconds past J2000, per tag."""
    (t1, t2), _, _ = _erfa_chain(tags, None)
    out = np.empty(len(tags))
    for i, tag in enumerate(tags):
        tt_spice = spice.unitim(spice.str2et(_iso(tag).replace("T", " ") + " UTC"), "TDB", "TDT")
        tt_erfa = (t1[i] - J2000_JD) * DAY_S + t2[i] * DAY_S
        out[i] = tt_spice - tt_erfa
    return out


@pytest.fixture(scope="module")
def tags():
    load_spice_kernels(None, clear=False)
    return time_grid()


def test_grid_covers_every_leap_second_and_the_span(tags):
    days = leap_second_days()
    assert len(days) == 27                     # naif0012: 1972-06-30 ... 2016-12-31
    assert days[0] == _dt.date(1972, 6, 30) and days[-1] == _dt.date(2016, 12, 31)
    assert tags[0][:3] == (1972, 1, 1)
    assert sum(1 for t in tags if t[5] >= 60.0) == 3 * 27
    assert max(t[0] for t in tags) == 2050


def test_tai_minus_utc_vs_erfa_dat_1972_2050(tags):
    diff, _ = leap_differences(tags)
    # T_LEAP: both tables hold integer seconds exactly; any difference is a table error.
    assert np.all(diff == 0.0), f"TAI-UTC differs at {int(np.count_nonzero(diff))} tags"


@pytest.mark.parametrize("site_name", [None, *SITES], ids=["geocentric", *SITES])
def test_utc_tt_tdb_chain_vs_erfa_1972_2050(tags, site_name):
    diff = chain_differences(tags, site_name)
    worst = int(np.argmax(np.abs(diff)))
    assert math.isfinite(float(diff[worst]))
    # T_CHAIN: 1 ns, the programme value (vv-program.md WP5.2), unchanged.
    assert abs(diff[worst]) <= CHAIN_LIMIT_S, (
        f"max |TDB - ERFA| = {abs(diff[worst]):.3e} s at {_iso(tags[worst])} ({site_name or 'geocentric'})")


def test_utc_tt_chain_vs_spice_str2et_1972_2050(tags):
    diff = spice_tt_differences(tags)
    worst = int(np.argmax(np.abs(diff)))
    # T_SPICE_TT: 1 us = 4 ulp of a float64 ET at 2050 (see SPICE_TT_LIMIT_S).
    assert abs(diff[worst]) <= SPICE_TT_LIMIT_S, (
        f"max |TT_SPICE - TT_ERFA| = {abs(diff[worst]):.3e} s at {_iso(tags[worst])}")
