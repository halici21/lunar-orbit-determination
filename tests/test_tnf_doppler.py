"""F5 WP5.5: two-way counted Doppler from TRK-2-34 total-count phase (src/lunar_od/tnf_doppler.py).

Oracle: closed form. A constant received sky frequency f_R gives N = f_R Tc cycles per interval, so the
observable is F2 = M2 f_ref - f_R [Hz] and v = (c/2) (1 - f_R / (M2 f_ref)) [m/s equivalent] exactly.
"""
from __future__ import annotations

from fractions import Fraction

import pytest

from lunar_od.exceptions import TrackingFileFormatError
from lunar_od.tnf_doppler import INVALID_FLAG, PHASE_RESTART, CountInterval, form_count_intervals, station_ramps
from lunar_od.trk234 import RampRecord, TotalCountPhase, UtcTag

from lunar_od.constants import SPEED_OF_LIGHT_M_S as C
M2 = Fraction(240, 221)
F_REF = 2099066619.0
#: received sky frequency of a spacecraft receding at 1234.5 m/s with a non-integer cycle count per second
F_R = Fraction(2279511987) + Fraction(3, 8)


def _sample(sec: float, *, phase_cycles: Fraction, station=24, start=0.0, prdx=2, ul_prdx=None, band=1,
            scft=177, fts=True, lock=4) -> TotalCountPhase:
    q32 = phase_cycles * (1 << 32)
    assert q32.denominator == 1
    return TotalCountPhase(tag=UtcTag(2012, 62, sec), phase_start=UtcTag(2012, 62, start), phase_q32=int(q32),
                           count_time_s=1.0, spacecraft_id=scft, downlink_station=station, downlink_channel=5,
                           predicts_mode=prdx, uplink_predicts_station=station if ul_prdx is None else ul_prdx,
                           uplink_band=band, downlink_band=band, fts_synced=fts, carrier_lock=lock,
                           turnaround_numerator=240, turnaround_denominator=221, receive_delay_s=0.0)


def _stream(secs, **kw):
    big = Fraction(10 ** 14)   # a total-count phase far beyond float64's exact integers in 2**-32 units
    return [_sample(s, phase_cycles=big + F_R * Fraction(s), **kw) for s in secs]


def test_constant_frequency_gives_the_closed_form_observable():
    intervals, tally = form_count_intervals(_stream(range(100, 131)), 177)
    assert [iv.start.seconds for iv in intervals] == [100.0, 110.0, 120.0]
    assert tally == {"TWO_WAY": 31}
    for iv in intervals:
        assert iv.usable and iv.turnaround == M2
        assert Fraction(iv.delta_phase_q32, 1 << 32) == F_R * 10
        # one rounding of an exact rational: equal to the float of the closed form
        assert iv.doppler_hz(F_REF) == float(M2 * Fraction(F_REF) - F_R)
        assert iv.range_rate_mps(F_REF) == float(Fraction(C) / 2 * (1 - F_R / (M2 * Fraction(F_REF))))
    # the sign convention: f_R below M2 f_ref means a receding spacecraft (positive range rate)
    assert intervals[0].range_rate_mps(F_REF) > 0.0


def test_selection_codes_and_gaps():
    data = (_stream(range(100, 121)) + _stream([100, 110], station=34, prdx=1)
            + _stream([100, 110], station=54, ul_prdx=34) + _stream([100, 110], station=65, band=2)
            + _stream([100, 110], scft=181))
    intervals, tally = form_count_intervals(data, 177)
    assert tally == {"NOT_TWO_WAY": 4, "OTHER_BAND": 2, "OTHER_SPACECRAFT": 2, "TWO_WAY": 21}
    assert {iv.station for iv in intervals} == {24}
    restart = _stream([200]) + _stream([210], start=205.0) + _stream([220], start=205.0, lock=5)
    intervals, _ = form_count_intervals(restart, 177)
    assert [iv.codes for iv in intervals] == [(PHASE_RESTART,), (INVALID_FLAG,)]
    missing = _stream([300, 320])            # 310 is absent: no interval, no guess
    assert form_count_intervals(missing, 177)[0] == []


def test_off_grid_samples_and_duplicates():
    intervals, _ = form_count_intervals(_stream([101, 111, 121]), 177)
    assert intervals == []                    # endpoints must sit on the 10 s grid
    with pytest.raises(TrackingFileFormatError, match="two samples"):
        form_count_intervals(_stream([100, 100]), 177)
    with pytest.raises(ValueError):
        CountInterval(24, UtcTag(2012, 62, 0.0), 0.0, 1, M2, ())


def _ramp(sec, freq=2.1e9, rate=0.5, station=24):
    return RampRecord(tag=UtcTag(2012, 62, sec), station=station, band=1, spacecraft_id=177, frequency_hz=freq,
                      rate_hz_per_s=rate, ramp_type=1, fts_synced=True)


def test_station_ramps_order_and_fail_closed():
    ramps = [_ramp(30.0), _ramp(10.0), _ramp(20.0, station=34)]
    assert [r.tag.seconds for r in station_ramps(ramps, 24, 177)] == [10.0, 30.0]
    with pytest.raises(TrackingFileFormatError, match="invalid ramp"):
        station_ramps([_ramp(10.0, freq=0.0)], 24, 177)
    with pytest.raises(TrackingFileFormatError, match="strictly increasing"):
        station_ramps([_ramp(10.0), _ramp(10.0)], 24, 177)
