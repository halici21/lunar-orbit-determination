"""F5 WP5.5: ODF (TRK-2-18) reader, the oracle of the TRK-2-34 reader (src/lunar_od/odf.py).

Oracle: the bit layout of DSN 820-013 TRK-2-18 Change 3 Tables 3-1 to 3-8, packed here field by field from
the item widths. Synthetic records only; no real data file is used.
"""
from __future__ import annotations

import struct
from fractions import Fraction

import pytest

from lunar_od.exceptions import TrackingFileFormatError
from lunar_od.odf import read_odf


def _rec(*words: int) -> bytes:
    return struct.pack(">9I", *(w & 0xFFFFFFFF for w in (list(words) + [0] * 9)[:9]))


def _header(key: int, secondary: int = 0, start: int = 0) -> bytes:
    return _rec(key, secondary, 1, start)


def _pack(fields: list[tuple[int, int]]) -> int:
    """Concatenate (value, bit width) fields, first field in the most significant bits."""
    out = 0
    for value, width in fields:
        assert 0 <= value < 1 << width
        out = (out << width) | value
    return out


def _doppler_record() -> bytes:
    w2 = _pack([(500, 10), (77000, 22)])
    w5 = _pack([(2, 3), (24, 7), (24, 7), (0, 2), (12, 6), (1, 2), (1, 2), (1, 2), (0, 1)])
    ref_mhz = 2099066619125                       # 2 099 066 619.125 Hz in mHz, an I46 split 22 + 24 bits
    w67 = _pack([(5, 7), (177, 10), (1, 1), (ref_mhz >> 24, 22), (ref_mhz & 0xFFFFFF, 24)])
    w89 = _pack([(0, 20), (1000, 22), (77000, 22)])
    return _rec(1961804853, w2, -135, -151548861, w5, w67 >> 32, w67, w89 >> 32, w89)


def _ramp_record(station=24) -> bytes:
    # start 1961799904.25 s, rate -8.54209 Hz/s, frequency 2 099 058 625.472931 Hz, end 1961800001 s
    return _rec(1961799904, 250000000, -8, -542090000, (2 << 10) | station, 99058625, 472931000, 1961800001, 0)


def _file(*groups: bytes) -> bytes:
    label = _header(101) + _rec(*struct.unpack(">2I", b"TDDS    "), *struct.unpack(">2I", b"AMMOS   "), 177,
                                120101, 120000, 19500101, 0)
    ident = _header(107, 0, 2) + b"TIMETAG OBSRVBL FREQ,ANCILLARY-DATA "
    return label + ident + b"".join(groups) + _header(-1) + bytes(36 * 3)


def test_doppler_and_ramp_records_round_trip_exactly():
    c = read_odf(_file(_header(109, 0, 4), _doppler_record(), _header(2030, 24), _ramp_record()))
    assert (c.spacecraft_id, c.system_id, c.program_id, c.groups) == (177, "TDDS", "AMMOS", (101, 107, 109, 2030, -1))
    (o,) = c.observations
    assert (o.time_s, o.time_ms, o.receive_delay_ns, o.transmit_delay_ns) == (1961804853, 500, 77000, 77000)
    assert o.observable == Fraction(-135) + Fraction(-151548861, 10 ** 9)
    assert (o.receiving_station, o.transmitting_station, o.data_type, o.valid) == (24, 24, 12, True)
    assert (o.downlink_band, o.uplink_band, o.exciter_band, o.channel, o.spacecraft_id) == (1, 1, 1, 5, 177)
    assert o.receiver_exciter_independent and o.count_time_cs == 1000
    assert o.reference_frequency_hz == Fraction(2099066619125, 1000)
    (r,) = c.ramps
    assert (r.station, r.start_ns, r.end_ns) == (24, 1961799904250000000, 1961800001000000000)
    assert r.rate_hz_per_s == Fraction(-854209, 100000)
    assert r.frequency_hz == Fraction(2099058625472931, 10 ** 6)


@pytest.mark.parametrize("data, message", [
    (lambda: _file(_header(109, 0, 4), _doppler_record())[:-1], "not a multiple"),
    (lambda: _file(_header(109, 0, 4), _doppler_record())[:-36 * 4], "no end-of-file group"),
    (lambda: _file(_header(109, 0, 4), _doppler_record()) + _rec(7), "after the end-of-file"),
    (lambda: _file(_header(2030, 24), _ramp_record(), _header(109, 0, 4)), "out of order"),
    (lambda: _file(_header(999)), "unknown group"),
    (lambda: _file(_header(2030, 34), _ramp_record(24)), "inside the group of station 34"),
    (lambda: _file(_header(109, 0, 4), _rec(1, 0, 0, 0, 1 << 29, 1)), "format ID 1"),
    (lambda: _file()[72:], "does not start with the file label"),
])
def test_structural_violations_fail_closed(data, message):
    with pytest.raises(TrackingFileFormatError, match=message):
        read_odf(data())
