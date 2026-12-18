"""Reader for DSN Orbit Data Files (ODF, TRK-2-18), the test oracle of the TRK-2-34 reader (F5 WP5.5).

Format: DSN 820-013 module TRK-2-18 Change 3, archived as ``document/nav023_odf_2_18_rev3.htm`` in PDS volume
GRAIL-L-RSS-2-EDR-V1.0 [dsn820013trk218]. A file is a sequence of 36-byte logical records (nine big-endian
32-bit words). Groups appear in this order, each opened by a header record whose words 5 and 6 are zero:
file label (primary key 101), identifier (107), orbit data (109), ramp groups (2030, one per station,
secondary key = station), clock offsets (2040), data summary (105), end of file (-1). After the end-of-file
header only all-zero filler records may follow.

Decoded here: the orbit data records (Table 3-3b) and the ramp records (Table 3-4b). Times are seconds past
1950-01-01 00:00 UTC, split into an integer and a fraction (milliseconds for orbit data, 1e-9 s for ramps);
observables are an integer part plus a signed fraction in 1e-9 units (Hz for Doppler).
"""
from __future__ import annotations

import struct
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from lunar_od._scimeta import scientific_method, source
from lunar_od.exceptions import TrackingFileFormatError

__all__ = ["OdfObservation", "OdfRamp", "OdfContents", "read_odf", "read_odf_file", "RECORD_BYTES"]

RECORD_BYTES = 36
_WORDS = struct.Struct(">9I")
_GROUP_ORDER = (101, 107, 109, 2030, 2040, 105, -1)
_ORBIT_DATA_FORMAT_ID = 2


def _s32(x: int) -> int:
    return x - (1 << 32) if x >= 1 << 31 else x


@dataclass(frozen=True)
class OdfObservation:
    """One orbit data record (Table 3-3b)."""

    #: record time tag, seconds past 1950-01-01 UTC (integer part, milliseconds)
    time_s: int
    time_ms: int
    receive_delay_ns: int
    #: observable as an exact integer in 1e-9 units of its data type (Hz for Doppler)
    observable_e9: int
    receiving_station: int
    transmitting_station: int
    network_id: int
    data_type: int
    downlink_band: int
    uplink_band: int
    exciter_band: int
    valid: bool
    channel: int
    spacecraft_id: int
    receiver_exciter_independent: bool
    reference_frequency_mhz: int
    item20: int
    #: compression (count) time in units of 0.01 s for Doppler
    count_time_cs: int
    transmit_delay_ns: int

    @property
    def observable(self) -> Fraction:
        return Fraction(self.observable_e9, 10 ** 9)

    @property
    def reference_frequency_hz(self) -> Fraction:
        return Fraction(self.reference_frequency_mhz, 1000)


@dataclass(frozen=True)
class OdfRamp:
    """One ramp record (Table 3-4b); times in 1e-9 s and frequency in 1e-9 Hz units, exact."""

    station: int
    start_ns: int
    end_ns: int
    rate_e9: int
    frequency_e9: int

    @property
    def frequency_hz(self) -> Fraction:
        return Fraction(self.frequency_e9, 10 ** 9)

    @property
    def rate_hz_per_s(self) -> Fraction:
        return Fraction(self.rate_e9, 10 ** 9)


@dataclass(frozen=True)
class OdfContents:
    spacecraft_id: int
    system_id: str
    program_id: str
    observations: tuple[OdfObservation, ...]
    ramps: tuple[OdfRamp, ...]
    groups: tuple[int, ...]


def _fail(index: int, what: str) -> TrackingFileFormatError:
    return TrackingFileFormatError(f"ODF record {index}: {what}")


def _observation(w: tuple[int, ...], index: int) -> OdfObservation:
    w5 = w[4]
    if w5 >> 29 != _ORBIT_DATA_FORMAT_ID:
        raise _fail(index, f"orbit data format ID {w5 >> 29}, expected 2")
    tail = (w[7] << 32) | w[8]
    item20 = tail >> 44
    return OdfObservation(
        time_s=w[0], time_ms=w[1] >> 22, receive_delay_ns=w[1] & 0x3FFFFF,
        observable_e9=_s32(w[2]) * 10 ** 9 + _s32(w[3]),
        receiving_station=(w5 >> 22) & 0x7F, transmitting_station=(w5 >> 15) & 0x7F, network_id=(w5 >> 13) & 3,
        data_type=(w5 >> 7) & 0x3F, downlink_band=(w5 >> 5) & 3, uplink_band=(w5 >> 3) & 3,
        exciter_band=(w5 >> 1) & 3, valid=(w5 & 1) == 0,
        channel=w[5] >> 25, spacecraft_id=(w[5] >> 15) & 0x3FF, receiver_exciter_independent=bool((w[5] >> 14) & 1),
        reference_frequency_mhz=((((w[5] & 0x3FFF) << 8) | (w[6] >> 24)) << 24) | (w[6] & 0xFFFFFF),
        item20=item20 - (1 << 20) if item20 >= 1 << 19 else item20,
        count_time_cs=(tail >> 22) & 0x3FFFFF, transmit_delay_ns=tail & 0x3FFFFF)


def _ramp(w: tuple[int, ...], station: int, index: int) -> OdfRamp:
    if (w[4] & 0x3FF) != station:
        raise _fail(index, f"ramp record of station {w[4] & 0x3FF} inside the group of station {station}")
    if w[1] >= 10 ** 9 or w[8] >= 10 ** 9 or w[6] >= 10 ** 9 or w[5] >= 10 ** 9:
        raise _fail(index, "ramp fractional field out of range")
    return OdfRamp(station=station, start_ns=w[0] * 10 ** 9 + w[1], end_ns=w[7] * 10 ** 9 + w[8],
                   rate_e9=_s32(w[2]) * 10 ** 9 + _s32(w[3]),
                   frequency_e9=((w[4] >> 10) * 10 ** 9 + w[5]) * 10 ** 9 + w[6])


def _header(w: tuple[int, ...], index: int, last_rank: int) -> tuple[int, int, int]:
    """(primary key, secondary key, rank in the group order) of a header record."""
    key = _s32(w[0])
    if key not in _GROUP_ORDER:
        raise _fail(index, f"unknown group primary key {key}")
    rank = _GROUP_ORDER.index(key)
    if rank < last_rank or (rank == last_rank and key != 2030):
        raise _fail(index, f"group {key} out of order")
    if any(w[4:]):
        raise _fail(index, "header record words 5-9 are not zero")
    return key, w[1], rank


def _label(records: list[tuple[int, ...]], raw: bytes) -> tuple[int, str, str]:
    if len(records) < 6 or _s32(records[0][0]) != 101 or _s32(records[2][0]) != 107:
        raise _fail(0, "file does not start with the file label and identifier groups")
    return records[1][4], raw[36:44].decode("ascii", "replace").strip(), raw[44:52].decode("ascii", "replace").strip()


@scientific_method("lunar_od.odf.read_odf", operation="radiometrics.tracking_file.decode")
@source("REF-DSN820013TRK218", where="sec. 3, Tables 3-3a/b, 3-4a/b and 3-8; Section 2 notes (5), (7), (8)",
        review="equation_read", note="every bit field of Tables 3-3b and 3-4b compared with the decoder")
def read_odf(data: bytes) -> OdfContents:
    """Decode one ODF held in memory; fails closed on any structural violation (module docstring)."""
    raw = bytes(data)
    if len(raw) % RECORD_BYTES:
        raise TrackingFileFormatError(f"ODF length {len(raw)} is not a multiple of {RECORD_BYTES} bytes")
    records = [_WORDS.unpack_from(raw, k) for k in range(0, len(raw), RECORD_BYTES)]
    spacecraft, system_id, program_id = _label(records, raw)
    obs: list[OdfObservation] = []
    ramps: list[OdfRamp] = []
    groups: list[int] = []
    key, secondary, rank = None, 0, -1
    for i, w in enumerate(records):
        if key == -1:
            if any(w):
                raise _fail(i, "data after the end-of-file group")
            continue
        if w[4] == 0 and w[5] == 0:
            key, secondary, rank = _header(w, i, rank)
            groups.append(key)
        elif key == 109:
            obs.append(_observation(w, i))
        elif key == 2030:
            ramps.append(_ramp(w, secondary, i))
        elif key not in (101, 107, 2040, 105):
            raise _fail(i, "data record before the first group header")
    if key != -1:
        raise TrackingFileFormatError("ODF has no end-of-file group")
    return OdfContents(spacecraft, system_id, program_id, tuple(obs), tuple(ramps), tuple(groups))


def read_odf_file(path: str | Path) -> OdfContents:
    """:func:`read_odf` of a file on disk."""
    return read_odf(Path(path).read_bytes())
