"""F5 WP5.5: TRK-2-34 reader (src/lunar_od/trk234.py) on synthetic SFDUs built from the specification tables.

Oracle: the byte layout of DSN 820-013 TRK-2-34 Rev J-1 (Tables 3-1 to 3-23, Appendix B), written out here
field by field independently of the module's constants. No real data file is used.
"""
from __future__ import annotations

import struct
from fractions import Fraction

import pytest

from lunar_od.exceptions import TrackingFileFormatError
from lunar_od.trk234 import UtcTag, read_tnf

# data type -> (data description, secondary CHDO type, aggregation length); Table 3-1, Tables 3-3 to 3-7
_DDP = {0: b"C123", 1: b"C124", 6: b"C125", 9: b"C123", 17: b"C125"}
_SECONDARY = {0: 132, 1: 133, 6: 134, 9: 132, 17: 134}
_AGG = {132: 78, 133: 122, 134: 136}


def _label(ddp: bytes, length: int, authority=b"NJPL", version=b"2", cls=b"I") -> bytes:
    return authority + version + cls + b"00" + ddp + struct.pack(">Q", length)


def _secondary_134(scft=177, year=2012, doy=62, sec=100.0, dl_dss=24, prdx=2, ul_prdx=24, ul_band=1,
                   dl_band=1, fts=1, lock=4, turn=(240, 221), rcv_delay=7.7e-5) -> bytes:
    s = bytearray(128)
    struct.pack_into(">HH", s, 0, 134, 124)
    s[7] = scft
    struct.pack_into(">HHd", s, 12, year, doy, sec)
    s[31] = ul_band
    s[50], s[52], s[53], s[54] = dl_dss, 5, prdx, ul_prdx
    s[64], s[65] = fts, lock
    struct.pack_into(">d", s, 68, rcv_delay)
    s[83] = dl_band
    struct.pack_into(">II", s, 104, *turn)
    return bytes(s)


def _secondary_132(scft=177, year=2012, doy=62, sec=50.0, ul_dss=24, band=1) -> bytes:
    s = bytearray(70)
    struct.pack_into(">HH", s, 0, 132, 66)
    s[7] = scft
    struct.pack_into(">HHd", s, 16, year, doy, sec)
    s[34], s[35], s[42] = ul_dss, band, 1
    return bytes(s)


def _sfdu(dtype: int, secondary: bytes, tracking_value: bytes, *, agg=None, ddp=None, length=None) -> bytes:
    sec_type = _SECONDARY[dtype]
    agg_len = _AGG[sec_type] if agg is None else agg
    body = struct.pack(">HH", 1, agg_len) + struct.pack(">HHBBBB", 2, 4, 6, 14, 36, dtype) + secondary
    body += struct.pack(">HH", 10, len(tracking_value)) + tracking_value
    return _label(_DDP[dtype] if ddp is None else ddp, len(body) if length is None else length) + body


def _dt17(phases_q32: list[int], start_sec=0.0, step=1.0, **sec_kw) -> bytes:
    v = bytearray(46 - 4)
    struct.pack_into(">B", v, 0, 1)
    struct.pack_into(">H", v, 24, len(phases_q32))
    struct.pack_into(">f", v, 26, step)
    struct.pack_into(">HHd", v, 30, 2012, 62, start_sec)
    for q in phases_q32:
        v += struct.pack(">III", q >> 64, (q >> 32) & 0xFFFFFFFF, q & 0xFFFFFFFF) + struct.pack(">fBB", 0.0, 0, 0)
        v += bytes(4)
    v += bytes(8)
    return _sfdu(17, _secondary_134(**sec_kw), bytes(v))


def _dt9(freq=2.1e9, rate=-0.25, ramp_type=1, **sec_kw) -> bytes:
    v = bytearray(38)
    struct.pack_into(">dd", v, 12, freq, rate)
    v[28] = ramp_type
    return _sfdu(9, _secondary_132(**sec_kw), bytes(v))


def _dt6(count=123456.25) -> bytes:
    v = bytearray(176)
    struct.pack_into(">d", v, 10, 2.1e9)
    struct.pack_into(">d", v, 18, 1.0e6)
    struct.pack_into(">d", v, 26, count)
    return _sfdu(6, _secondary_134(), bytes(v))


def _dt1() -> bytes:
    """A downlink carrier phase SFDU (Table 3-1: 358 bytes after the label); its content is not decoded."""
    return _sfdu(1, struct.pack(">HH", 133, 110) + bytes(110), bytes(358 - 4 - 122 - 4))


BIG_PHASE = (123456 << 64) | (789 << 32) | 0x80000000   # ~2.3e24 q32 units: beyond float64 integer precision


def test_round_trip_of_decoded_types_is_exact():
    data = _dt9(sec=50.0) + _dt17([BIG_PHASE, BIG_PHASE + (2271 << 32) + 5], start_sec=90.0, sec=100.0) \
        + _dt6() + _dt1()
    c = read_tnf(data)
    assert (c.n_sfdus, c.n_bytes, c.counts_by_type) == (4, len(data), {1: 1, 6: 1, 9: 1, 17: 1})
    assert c.catalog is None
    a, b = c.phases
    assert a.phase_q32 == BIG_PHASE and b.phase_q32 - a.phase_q32 == (2271 << 32) + 5
    assert b.phase_cycles - a.phase_cycles == Fraction(2271) + Fraction(5, 1 << 32)
    assert (a.tag, b.tag, a.phase_start) == (UtcTag(2012, 62, 100.0), UtcTag(2012, 62, 101.0), UtcTag(2012, 62, 90.0))
    assert (a.spacecraft_id, a.downlink_station, a.predicts_mode, a.uplink_predicts_station) == (177, 24, 2, 24)
    assert (a.uplink_band, a.downlink_band, a.fts_synced, a.carrier_lock) == (1, 1, True, 4)
    assert (a.turnaround_numerator, a.turnaround_denominator, a.receive_delay_s) == (240, 221, 7.7e-5)
    (r,) = c.ramps
    assert (r.station, r.band, r.frequency_hz, r.rate_hz_per_s, r.ramp_type, r.tag) == \
        (24, 1, 2.1e9, -0.25, 1, UtcTag(2012, 62, 50.0))
    (d,) = c.doppler_counts
    assert (d.uplink_frequency_hz, d.bias_frequency_hz, d.count_cycles, d.valid) == (2.1e9, 1.0e6, 123456.25, True)


def test_file_header_is_decoded_and_eof_marker_accepted():
    catalog = b"PDS_VERSION_ID = PDS3\r\nSPACECRAFT_ID = 177\r\n"
    head = b"CCSD3ZF0000100000001" + b"NJPL3KS0PDSX$T-2-34$" + catalog + b"CCSD$$MARKER$T-2-34$" \
        + b"NJPL3IF0T23400000001"
    c = read_tnf(head + _dt9() + b"EOFMARK!")
    assert c.catalog == catalog.decode() and c.counts_by_type == {9: 1}


def test_calendar_and_day_seconds():
    t = UtcTag(2012, 62, 3600.5)
    assert t.calendar() == (2012, 3, 2, 3600.5)
    assert UtcTag(2012, 63, 0.0).day_seconds() - t.day_seconds() == 86400.0 - 3600.5


@pytest.mark.parametrize("mutate, message", [
    (lambda d: b"XJPL" + d[4:], "NJPL version-2"),
    (lambda d: d[:4] + b"3" + d[5:], "NJPL version-2"),
    (lambda d: d[:5] + b"K" + d[6:], "NJPL version-2"),
    (lambda d: d[:8] + b"C999" + d[12:], "unknown data description"),
    (lambda d: d[:12] + struct.pack(">Q", 10 ** 6) + d[20:], "overruns"),
    (lambda d: d[:-3], "overruns"),
    (lambda d: d + b"NJPL2I", "partial SFDU label"),
    (lambda d: d[:31] + bytes([0]) + d[32:], "data type 0 SFDU length 124, specification 162"),
    (lambda d: d[:31] + bytes([18]) + d[32:], "unknown data type"),
    (lambda d: d[:22] + struct.pack(">H", 77) + d[24:], "aggregation CHDO"),
    (lambda d: d[:28] + bytes([7]) + d[29:], "primary CHDO"),
])
def test_structural_violations_fail_closed(mutate, message):
    data = _dt9()
    assert read_tnf(data).counts_by_type == {9: 1}
    with pytest.raises(TrackingFileFormatError, match=message):
        read_tnf(mutate(data))


def test_wrong_lengths_and_descriptions_fail_closed():
    with pytest.raises(TrackingFileFormatError, match="data type 9 under data description"):
        read_tnf(_dt9()[:8] + b"C125" + _dt9()[12:])
    good = _dt17([1, 2])
    bad_n = good[:160 + 28] + struct.pack(">H", 3) + good[160 + 30:]  # num_obs no longer matches the length
    with pytest.raises(TrackingFileFormatError, match="data type 17 SFDU length"):
        read_tnf(bad_n)
    with pytest.raises(TrackingFileFormatError, match="time tag out of range"):
        read_tnf(_dt9(doy=0))
    with pytest.raises(TrackingFileFormatError, match="end marker"):
        read_tnf(b"CCSD3ZF0000100000001NJPL3KS0PDSX$T-2-34$no marker here" + _dt9())
