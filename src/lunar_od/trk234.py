"""Reader for DSN TRK-2-34 tracking data files (TNF), F5 WP5.5.

Format: DSN 820-013 module TRK-2-34 Rev J-1, "DSN Tracking System Data Archival Format"
(2008), the copy archived as ``document/tnfsis.txt`` in PDS volume GRAIL-L-RSS-2-EDR-V1.0
[dsn820013trk234]. A file is a sequence of tracking-data SFDUs, optionally wrapped by the Appendix B file
header (primary label, K-object catalog, end marker, I-object label) and an 8-byte end-of-file marker. Every
SFDU is: a 20-byte SFDU label (control authority ``NJPL``, version ``2``, class ``I``, a data description
``C123``-``C127`` and the big-endian unsigned 8-byte length of the rest), the aggregation CHDO label (type 1),
the primary CHDO (type 2; major data class 6, minor data class 14, format code = data type 0-17), one
secondary CHDO (types 132-136, chosen by the data type) and the tracking-data CHDO (type 10). All numbers are
big-endian; RE-4/RE-8 are IEEE single/double.

The reader walks the file by the length fields, checks every fixed value and stops with
:class:`lunar_od.exceptions.TrackingFileFormatError` at the first violation. It decodes data type 6 (Doppler
count), 9 (uplink ramp) and 17 (total-count phase); every other type is framed, counted and skipped.

Time tags are UTC (year, day of year, seconds of day; 86400.x is a leap second). Phases are kept exactly as
integers in units of 2**-32 cycle (Table 3-23 note 8: phase = hi * 2**32 + lo + frac * 2**-32), because a
total-count phase reaches 1e14 cycles and float64 would lose ~0.02 cycle.
"""
from __future__ import annotations

import struct
from collections import Counter
from dataclasses import dataclass
from datetime import date, timedelta
from fractions import Fraction
from pathlib import Path

from lunar_od._scimeta import scientific_method, source
from lunar_od.exceptions import TrackingFileFormatError

__all__ = ["UtcTag", "TotalCountPhase", "RampRecord", "DopplerCount", "TnfContents", "read_tnf",
           "read_tnf_file", "SFDU_LABEL_BYTES"]

SFDU_LABEL_BYTES = 20
_LABEL = struct.Struct(">4s1s1s2s4sQ")
_DATA_DESCRIPTIONS = (b"C123", b"C124", b"C125", b"C126", b"C127")
#: Table 3-1: the secondary CHDO type of each data type.
_SECONDARY_BY_TYPE = {0: 132, 2: 132, 4: 132, 9: 132, 1: 133, 3: 133, 5: 133, 10: 135, 12: 136, 13: 136,
                      **{t: 134 for t in (6, 7, 8, 11, 14, 15, 16, 17)}}
#: Tables 3-3 to 3-7: aggregation CHDO length (primary + secondary CHDO bytes) per secondary type.
_AGGREGATION_LENGTH = {132: 78, 133: 122, 134: 136, 135: 100, 136: 110}
#: Section 3.1.3: SFDU length (bytes after the label) of the fixed-length data types.
_SFDU_LENGTH = {0: 162, 1: 358, 2: 194, 3: 304, 4: 218, 5: 332, 6: 320, 7: 330, 8: 178, 9: 124, 10: 204,
                11: 182, 12: 164, 13: 160, 14: 304, 15: 194}
#: data description required for the decoded types.
_DESCRIPTION_OF_DECODED = {6: b"C125", 9: b"C123", 17: b"C125"}
_FILE_PRIMARY_LABEL = b"CCSD3ZF0000100000001"
_FILE_END_MARKER = b"CCSD$$MARKER$T-2-34$"
_FILE_I_LABEL = b"NJPL3IF0T23400000001"
_EOF_MARKER_BYTES = 8


@dataclass(frozen=True)
class UtcTag:
    """UTC epoch as recorded: year, day of year (1-366) and seconds of day (0 <= s < 86401)."""

    year: int
    doy: int
    seconds: float

    def __post_init__(self) -> None:
        if not (1950 <= self.year <= 2100 and 1 <= self.doy <= 366 and 0.0 <= self.seconds < 86401.0):
            raise TrackingFileFormatError(f"time tag out of range: {self.year}-{self.doy} {self.seconds} s")

    def calendar(self) -> tuple[int, int, int, float]:
        """(year, month, day, seconds of day), the tag form of :func:`lunar_od.station_time.utc_to_tdb_seconds`."""
        d = date(self.year, 1, 1) + timedelta(days=self.doy - 1)
        return d.year, d.month, d.day, float(self.seconds)

    def day_seconds(self) -> float:
        """Seconds since 2000-01-01 00:00 UTC counting 86400 s per day (leap seconds not counted): an
        ordering key and a difference that is exact between tags of days without a leap second."""
        days = (date(self.year, 1, 1) - date(2000, 1, 1)).days + self.doy - 1
        return days * 86400.0 + float(self.seconds)

    def shifted(self, seconds: float) -> UtcTag:
        """The tag ``seconds`` later inside the same day (raises across midnight; sample offsets are small)."""
        s = float(self.seconds) + float(seconds)
        if not 0.0 <= s < 86400.0:
            raise TrackingFileFormatError("a TRK-2-34 sample offset crosses midnight; not supported")
        return UtcTag(self.year, self.doy, s)


@dataclass(frozen=True)
class TotalCountPhase:
    """One data type 17 sample (Table 3-23) with the derived secondary CHDO 134 fields it needs."""

    tag: UtcTag
    phase_start: UtcTag
    #: reported observable phi_i - phi_start (note 36) in units of 2**-32 cycle, exact
    phase_q32: int
    count_time_s: float
    spacecraft_id: int
    downlink_station: int
    downlink_channel: int
    #: predicts mode: 1 one-way, 2 two-way, 3 three-way (Table 3-6)
    predicts_mode: int
    uplink_predicts_station: int
    uplink_band: int
    #: validated downlink band (1 S, 2 X, 3 Ka)
    downlink_band: int
    fts_synced: bool
    carrier_lock: int
    turnaround_numerator: int
    turnaround_denominator: int
    #: receive time-tag delay [s]; -1.0 means not provided (Table 3-6 note 3)
    receive_delay_s: float

    @property
    def phase_cycles(self) -> Fraction:
        return Fraction(self.phase_q32, 1 << 32)


@dataclass(frozen=True)
class RampRecord:
    """One data type 9 record (Table 3-12): the sky-level uplink ramp starting at ``tag``."""

    tag: UtcTag
    station: int
    band: int
    spacecraft_id: int
    frequency_hz: float
    rate_hz_per_s: float
    #: 0 snap, 1 start of new ramp, 3 periodic report, 4 end of ramps, 5 terminated by operator
    ramp_type: int
    fts_synced: bool


@dataclass(frozen=True)
class DopplerCount:
    """One data type 6 record (Table 3-16; 26 m MFR stations only)."""

    tag: UtcTag
    spacecraft_id: int
    downlink_station: int
    uplink_frequency_hz: float
    bias_frequency_hz: float
    count_cycles: float
    valid: bool


@dataclass(frozen=True)
class TnfContents:
    """Everything the reader returns for one file."""

    n_bytes: int
    n_sfdus: int
    counts_by_type: dict[int, int]
    catalog: str | None
    phases: tuple[TotalCountPhase, ...]
    ramps: tuple[RampRecord, ...]
    doppler_counts: tuple[DopplerCount, ...]


def _fail(offset: int, what: str) -> TrackingFileFormatError:
    return TrackingFileFormatError(f"TRK-2-34 SFDU at byte {offset}: {what}")


def _u16(b: bytes, o: int) -> int:
    return int(struct.unpack_from(">H", b, o)[0])


def _u32(b: bytes, o: int) -> int:
    return int(struct.unpack_from(">I", b, o)[0])


def _f32(b: bytes, o: int) -> float:
    return float(struct.unpack_from(">f", b, o)[0])


def _f64(b: bytes, o: int) -> float:
    return float(struct.unpack_from(">d", b, o)[0])


def _tag(b: bytes, o: int, offset: int) -> UtcTag:
    try:
        return UtcTag(_u16(b, o), _u16(b, o + 2), _f64(b, o + 4))
    except TrackingFileFormatError as exc:
        raise _fail(offset, str(exc)) from None


def _check_label(b: bytes, p: int, stop: int) -> tuple[bytes, int]:
    """(data description, SFDU length) of the label at ``p``, every fixed value checked; SFDUs end at ``stop``."""
    if p + SFDU_LABEL_BYTES > stop:
        raise _fail(p, f"partial SFDU label ({stop - p} bytes left)")
    authority, version, cls, reserve, ddp, length = _LABEL.unpack_from(b, p)
    if authority != b"NJPL" or version != b"2" or cls != b"I" or reserve != b"00":
        raise _fail(p, f"label {bytes(b[p:p + 12])!r} is not an NJPL version-2 class-I tracking SFDU")
    if ddp not in _DATA_DESCRIPTIONS:
        raise _fail(p, f"unknown data description {ddp!r}")
    if p + SFDU_LABEL_BYTES + length > stop:
        raise _fail(p, f"length {length} overruns the file")
    return ddp, int(length)


def _check_chdos(b: bytes, p: int, ddp: bytes, length: int) -> tuple[int, int]:
    """(data type, offset of the tracking-data CHDO) after checking the CHDO structure of one SFDU."""
    q = p + SFDU_LABEL_BYTES
    if length < 12:
        raise _fail(p, f"length {length} too short for the CHDO labels")
    if _u16(b, q + 4) != 2 or _u16(b, q + 6) != 4 or b[q + 8] != 6 or b[q + 9] != 14:
        raise _fail(p, "primary CHDO is not type 2 / length 4 / data class 6-14")
    dtype = b[q + 11]
    secondary = _SECONDARY_BY_TYPE.get(dtype)
    if secondary is None:
        raise _fail(p, f"unknown data type {dtype}")
    if _u16(b, q) != 1 or _u16(b, q + 2) != _AGGREGATION_LENGTH[secondary]:
        raise _fail(p, f"aggregation CHDO of data type {dtype} is not type 1 / length "
                       f"{_AGGREGATION_LENGTH[secondary]}")
    if _u16(b, q + 12) != secondary or _u16(b, q + 14) != _AGGREGATION_LENGTH[secondary] - 12:
        raise _fail(p, f"secondary CHDO of data type {dtype} is not type {secondary}")
    if dtype in _DESCRIPTION_OF_DECODED and ddp != _DESCRIPTION_OF_DECODED[dtype]:
        raise _fail(p, f"data type {dtype} under data description {ddp!r}")
    t = q + 4 + _AGGREGATION_LENGTH[secondary]
    if _u16(b, t) != 10 or _u16(b, t + 2) != length - (t - q) - 4:
        raise _fail(p, f"tracking-data CHDO of data type {dtype} is not type 10 with the remaining length")
    _check_length(b, p, dtype, length, t)
    return dtype, t


def _check_length(b: bytes, p: int, dtype: int, length: int, t: int) -> None:
    if dtype in _SFDU_LENGTH:
        expected = _SFDU_LENGTH[dtype]
    elif dtype == 16:
        expected = length if (length - 182) % 18 == 0 and length >= 182 else -1
    elif t + 30 > p + SFDU_LABEL_BYTES + length:
        expected = 194
    else:  # 17: 194 + 22 N (Table 3-23)
        expected = 194 + 22 * _u16(b, t + 28)
    if length != expected:
        raise _fail(p, f"data type {dtype} SFDU length {length}, specification {expected}")


def _secondary_134(b: bytes, s: int, p: int) -> dict:
    return dict(tag=_tag(b, s + 12, p), spacecraft_id=b[s + 7], uplink_band=b[s + 31], downlink_station=b[s + 50],
                downlink_channel=b[s + 52], predicts_mode=b[s + 53], uplink_predicts_station=b[s + 54],
                fts_synced=b[s + 64] == 1, carrier_lock=b[s + 65], receive_delay_s=_f64(b, s + 68),
                downlink_band=b[s + 83], turnaround_numerator=_u32(b, s + 104),
                turnaround_denominator=_u32(b, s + 108))


def _decode_17(b: bytes, p: int, t: int) -> list[TotalCountPhase]:
    sec = _secondary_134(b, p + 32, p)
    tag = sec.pop("tag")
    n, step = _u16(b, t + 28), _f32(b, t + 30)
    start = _tag(b, t + 34, p)
    out = []
    for k in range(n):
        o = t + 46 + 22 * k
        q32 = (_u32(b, o) << 64) | (_u32(b, o + 4) << 32) | _u32(b, o + 8)
        out.append(TotalCountPhase(tag=tag.shifted(k * step) if k else tag, phase_start=start, phase_q32=q32,
                                   count_time_s=step, **sec))
    return out


def _decode_9(b: bytes, p: int, t: int) -> RampRecord:
    s = p + 32
    return RampRecord(tag=_tag(b, s + 16, p), station=b[s + 34], band=b[s + 35], spacecraft_id=b[s + 7],
                      frequency_hz=_f64(b, t + 16), rate_hz_per_s=_f64(b, t + 24), ramp_type=b[t + 32],
                      fts_synced=b[s + 42] == 1)


def _decode_6(b: bytes, p: int, t: int) -> DopplerCount:
    sec = _secondary_134(b, p + 32, p)
    return DopplerCount(tag=sec["tag"], spacecraft_id=sec["spacecraft_id"], downlink_station=sec["downlink_station"],
                        uplink_frequency_hz=_f64(b, t + 14), bias_frequency_hz=_f64(b, t + 22),
                        count_cycles=_f64(b, t + 30), valid=b[t + 51] == 0)


def _file_header(b: bytes) -> tuple[str | None, int, int]:
    """(catalog text or None, offset of the first tracking SFDU, end of the SFDU region)."""
    if not b.startswith(_FILE_PRIMARY_LABEL):
        return None, 0, len(b)
    if b[20:28] != b"NJPL3KS0":
        raise _fail(20, "file header K-object label is not NJPL3KS0")
    end = b.find(_FILE_END_MARKER, 40)
    if end < 0:
        raise _fail(40, "file header has no K-object end marker")
    if b[end + 20:end + 40] != _FILE_I_LABEL:
        raise _fail(end + 20, "file header I-object label is not NJPL3IF0T23400000001")
    if len(b) < end + 40 + _EOF_MARKER_BYTES:
        raise _fail(end + 40, "file with a header has no end-of-file marker")
    return b[40:end].decode("ascii", errors="replace"), end + 40, len(b) - _EOF_MARKER_BYTES


@scientific_method("lunar_od.trk234.read_tnf", operation="radiometrics.tracking_file.decode")
@source("REF-DSN820013TRK234", where="Tables 3-12, 3-16 and 3-23; Appendix A, note 8", review="equation_read",
        note="covers the decoded data types 9, 6 and 17; the framing tables were not re-read")
def read_tnf(data: bytes) -> TnfContents:
    """Frame and decode one TRK-2-34 file held in memory (see the module docstring)."""
    b = bytes(data)
    catalog, p, stop = _file_header(b)
    counts: Counter[int] = Counter()
    phases: list[TotalCountPhase] = []
    ramps: list[RampRecord] = []
    dop: list[DopplerCount] = []
    n = 0
    while p < stop:
        ddp, length = _check_label(b, p, stop)
        dtype, t = _check_chdos(b, p, ddp, length)
        counts[dtype] += 1
        if dtype == 17:
            phases.extend(_decode_17(b, p, t))
        elif dtype == 9:
            ramps.append(_decode_9(b, p, t))
        elif dtype == 6:
            dop.append(_decode_6(b, p, t))
        p += SFDU_LABEL_BYTES + length
        n += 1
    return TnfContents(len(b), n, dict(sorted(counts.items())), catalog, tuple(phases), tuple(ramps), tuple(dop))


def read_tnf_file(path: str | Path) -> TnfContents:
    """:func:`read_tnf` of a file on disk (read once, whole)."""
    return read_tnf(Path(path).read_bytes())
