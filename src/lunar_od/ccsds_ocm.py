"""CCSDS Orbit Comprehensive Message (OCM, CCSDS 502.0-B-3 Section 6): KVN writer (WP6.2).

Writes a determined trajectory and its covariances as one OCM with a metadata
section, one trajectory state time history (``TRAJ_START`` ... ``TRAJ_STOP``)
and, when covariances are given, one covariance time history (``COV_START`` ...
``COV_STOP``). A minimal reader for exactly this subset is provided for
round-trip tests; it is not a general OCM parser.

Source: CCSDS 502.0-B-3, *Orbit Data Messages*, Blue Book, April 2023,
Section 6 (OCM) and Tables 6-3 (metadata), 6-4 (trajectory) and 6-6
(covariance); bibliography key ``ccsds502b3``.

The library-to-CCSDS contract is the one of :mod:`lunar_od.ccsds_odm` and is
stated in every file as COMMENT lines:

* States are Moon-centred with SPICE ``J2000`` axes; written as
  ``CENTER_NAME = MOON`` and ``TRAJ_REF_FRAME = EME2000`` (SPICE J2000 is the
  SANA EME2000 frame; SANA ``MCI`` is Mars-centred and is never written).
* Epochs are SPICE ET = TDB seconds past J2000.0, written with
  ``TIME_SYSTEM = TDB`` as absolute calendar epochs (exact rational
  conversion, :func:`lunar_od.ccsds_odm.et_to_tdb_calendar`).
* Internal units are m and m/s; the file holds ``TRAJ_TYPE = CARTPV`` in km and
  km/s, and ``COV_TYPE = CARTPV`` in km**2, km**2/s and km**2/s**2, as the lower
  triangle (``COV_ORDERING = LTM``) in the order X, Y, Z, X_DOT, Y_DOT, Z_DOT.
  ``COV_UNITS`` is optional and is not written: its element count is read
  differently by implementations (Orekit 13 expects the 6 state-element units),
  and the CARTPV default units are the ones written here.
  17 significant digits are written, so the kilometre value read back is
  bit-identical to the kilometre value written.

OCM exists only in message version 3.0.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from lunar_od.ccsds_odm import (
    OdmFormatError,
    OemCovariance,
    OemSegment,
    _check_text,
    _contract_comments,
    _covariance_from_rows,
    _covariance_to_km,
    _float,
    _header_lines,
    _kvn,
    _lines,
    _num,
    _read_header,
    _validated_segment,
    et_to_tdb_calendar,
    tdb_calendar_to_et,
)

__all__ = [
    "OCM_VERSION",
    "OcmMessage",
    "format_ocm",
    "write_ocm",
    "read_ocm",
]

#: The only OCM message version (502.0-B-3).
OCM_VERSION = "3.0"

_KM = 1.0e3
_TRAJ_UNITS = "[km,km,km,km/s,km/s,km/s]"
_BASES = ("PREDICTED", "DETERMINED", "TELEMETRY", "SIMULATED", "OTHER")


@dataclass(frozen=True)
class OcmMessage:
    """An OCM as read back by :func:`read_ocm` (values in m, m/s; epochs ET = TDB s).

    ``segment`` carries the trajectory, its covariances, names, centre and frame
    in the same container the OEM writer uses.
    """

    version: str
    header: dict[str, str]
    metadata: dict[str, str]
    segment: OemSegment
    epoch_tzero_et_s: float
    traj_basis: str
    cov_basis: str | None
    #: The kilometre values exactly as parsed from the trajectory data lines.
    states_km: NDArray[np.float64] = field(default_factory=lambda: np.zeros((0, 6)))


def _check_basis(name: str, basis: str) -> str:
    value = _check_text(name, basis).upper()
    if value not in _BASES:
        raise OdmFormatError(f"{name} must be one of {_BASES}, got {basis!r}")
    return value


def _metadata_lines(seg: OemSegment, fmt, epoch_tzero_et_s: float) -> list[str]:
    lines = ["", "META_START"]
    lines += [f"COMMENT {c}" for c in _contract_comments(seg.center_name, seg.ref_frame)]
    lines += [f"COMMENT {c}" for c in seg.comments]
    lines += [
        f"OBJECT_NAME = {seg.object_name}",
        f"OBJECT_DESIGNATOR = {seg.object_id}",
        "TIME_SYSTEM = TDB",
        f"EPOCH_TZERO = {fmt(epoch_tzero_et_s)}",
        f"START_TIME = {fmt(seg.epochs_et_s[0])}",
        f"STOP_TIME = {fmt(seg.epochs_et_s[-1])}",
        "META_STOP",
    ]
    return lines


def _trajectory_lines(seg: OemSegment, fmt, basis: str) -> list[str]:
    lines = ["", "TRAJ_START", f"TRAJ_BASIS = {basis}"]
    if seg.interpolation is not None:
        lines.append(f"INTERPOLATION = {seg.interpolation}")
        lines.append(f"INTERPOLATION_DEGREE = {seg.interpolation_degree}")
    lines += [
        f"CENTER_NAME = {seg.center_name}",
        f"TRAJ_REF_FRAME = {seg.ref_frame}",
        f"USEABLE_START_TIME = {fmt(seg.usable_start_et_s)}",
        f"USEABLE_STOP_TIME = {fmt(seg.usable_stop_et_s)}",
        "TRAJ_TYPE = CARTPV",
        f"TRAJ_UNITS = {_TRAJ_UNITS}",
    ]
    for epoch, row in zip(seg.epochs_et_s, seg.states_m / _KM):
        lines.append(fmt(epoch) + " " + " ".join(_num(v) for v in row))
    lines.append("TRAJ_STOP")
    return lines


def _covariance_lines(seg: OemSegment, fmt, basis: str) -> list[str]:
    frames = {cov.cov_ref_frame or seg.ref_frame for cov in seg.covariances}
    if len(frames) != 1:
        raise OdmFormatError("one OCM covariance history needs a single COV_REF_FRAME")
    lines = ["", "COV_START", f"COV_BASIS = {basis}", f"COV_REF_FRAME = {frames.pop()}",
             "COV_TYPE = CARTPV", "COV_ORDERING = LTM"]
    for cov in seg.covariances:
        cov_km = _covariance_to_km(cov.covariance_m)
        terms = [cov_km[i, j] for i in range(6) for j in range(i + 1)]
        lines.append(fmt(cov.epoch_et_s) + " " + " ".join(_num(v) for v in terms))
    lines.append("COV_STOP")
    return lines


def format_ocm(segment: OemSegment, *, originator: str, creation_date: str | None = None,
               message_id: str | None = None, epoch_decimals: int = 6,
               epoch_tzero_et_s: float | None = None, traj_basis: str = "DETERMINED",
               cov_basis: str = "DETERMINED", header_comments: tuple[str, ...] = ()) -> str:
    """Return a KVN OCM (502.0-B-3 Section 6) for one trajectory and its covariances.

    ``segment`` uses the OEM container: strictly increasing epochs (ET = TDB s),
    states (N, 6) in m and m/s, covariances 6x6 in m and m/s units at epochs
    inside the span. ``epoch_tzero_et_s`` (EPOCH_TZERO, default: the first
    epoch) is written but every data line carries an absolute epoch.
    ``creation_date`` (UTC calendar string) defaults to now; pass it for
    byte-reproducible output.
    """
    seg = _validated_segment(segment)
    tzero = float(seg.epochs_et_s[0]) if epoch_tzero_et_s is None else float(epoch_tzero_et_s)
    fmt = lambda e: et_to_tdb_calendar(e, decimals=epoch_decimals)  # noqa: E731
    lines = _header_lines("OCM", OCM_VERSION, originator, creation_date, message_id,
                          list(header_comments))
    lines += _metadata_lines(seg, fmt, tzero)
    lines += _trajectory_lines(seg, fmt, _check_basis("TRAJ_BASIS", traj_basis))
    if seg.covariances:
        lines += _covariance_lines(seg, fmt, _check_basis("COV_BASIS", cov_basis))
    return "\n".join(lines) + "\n"


def write_ocm(path, segment: OemSegment, **kwargs) -> Path:
    """Write :func:`format_ocm` output to ``path`` (ASCII, LF line ends) and return it."""
    out = Path(path)
    out.write_text(format_ocm(segment, **kwargs), encoding="ascii", newline="\n")
    return out


# ---------------------------------------------------------------------------
# Minimal reader (round-trip subset)
# ---------------------------------------------------------------------------

def _block(lines: list[str], idx: int, start: str, stop: str) -> tuple[dict, list, int]:
    """Read ``start`` ... ``stop``: KVN keywords and data lines (epoch + numbers)."""
    keys: dict[str, str] = {}
    data: list[tuple[int, list[str]]] = []
    idx += 1
    while idx < len(lines) and lines[idx] != stop:
        line = lines[idx]
        if line and not line.startswith("COMMENT"):
            if "=" in line:
                key, value = _kvn(line, idx + 1)
                if key in keys:
                    raise OdmFormatError(f"line {idx + 1}: duplicate keyword {key} in {start}")
                keys[key] = value
            else:
                data.append((idx + 1, line.split()))
        idx += 1
    if idx >= len(lines):
        raise OdmFormatError(f"{start} without {stop}")
    return keys, data, idx + 1


def _require(keys: dict, required: tuple[str, ...], where: str) -> None:
    missing = [k for k in required if k not in keys]
    if missing:
        raise OdmFormatError(f"{where} is missing {missing}")


def _expect(keys: dict, key: str, value: str, where: str) -> None:
    if keys.get(key, value).upper() != value:
        raise OdmFormatError(f"{where}: {key} = {keys[key]!r} is not supported (only {value})")


def _parse_blocks(lines: list[str], idx: int) -> tuple[dict, dict, list, dict | None, list]:
    meta = traj = cov = None
    traj_data: list = []
    cov_data: list = []
    while idx < len(lines):
        line = lines[idx]
        if not line or line.startswith("COMMENT"):
            idx += 1
        elif line == "META_START" and meta is None:
            meta, _, idx = _block(lines, idx, "META_START", "META_STOP")
        elif line == "TRAJ_START" and traj is None:
            traj, traj_data, idx = _block(lines, idx, "TRAJ_START", "TRAJ_STOP")
        elif line == "COV_START" and cov is None:
            cov, cov_data, idx = _block(lines, idx, "COV_START", "COV_STOP")
        else:
            raise OdmFormatError(f"line {idx + 1}: unexpected {line!r} (this reader takes one "
                                 "META, one TRAJ and at most one COV block)")
    if meta is None or traj is None:
        raise OdmFormatError("OCM needs a META block and a TRAJ block")
    return meta, traj, traj_data, cov, cov_data


def _covariances(cov: dict | None, cov_data: list) -> tuple[OemCovariance, ...]:
    if cov is None:
        return ()
    _expect(cov, "COV_TYPE", "CARTPV", "COV block")
    _expect(cov, "COV_ORDERING", "LTM", "COV block")
    frame = cov.get("COV_REF_FRAME")
    out = []
    for lineno, tokens in cov_data:
        if len(tokens) != 22:
            raise OdmFormatError(f"line {lineno}: covariance line needs epoch + 21 values")
        terms = iter(_float(t, lineno) for t in tokens[1:])
        rows = [[next(terms) for _ in range(i + 1)] for i in range(6)]
        out.append(OemCovariance(tdb_calendar_to_et(tokens[0]),
                                 _covariance_from_rows(rows, lineno),
                                 None if frame is None else frame.upper()))
    return tuple(out)


def read_ocm(source) -> OcmMessage:
    """Read a KVN OCM written by :func:`format_ocm` (path or text); values in m, m/s."""
    lines = _lines(source)
    version, header, idx = _read_header(lines, "OCM")
    if version != OCM_VERSION:
        raise OdmFormatError(f"OCM version must be {OCM_VERSION}, got {version}")
    meta, traj, traj_data, cov, cov_data = _parse_blocks(lines, idx)
    _require(meta, ("TIME_SYSTEM", "EPOCH_TZERO"), "OCM metadata")
    _expect(meta, "TIME_SYSTEM", "TDB", "OCM metadata")
    _require(traj, ("CENTER_NAME", "TRAJ_REF_FRAME", "TRAJ_TYPE"), "TRAJ block")
    _expect(traj, "TRAJ_TYPE", "CARTPV", "TRAJ block")
    epochs, states = [], []
    for lineno, tokens in traj_data:
        if len(tokens) != 7:
            raise OdmFormatError(f"line {lineno}: CARTPV line needs epoch + 6 values")
        epochs.append(tdb_calendar_to_et(tokens[0]))
        states.append([_float(t, lineno) for t in tokens[1:]])
    if not epochs:
        raise OdmFormatError("TRAJ block has no data lines")
    degree = traj.get("INTERPOLATION_DEGREE")
    segment = _validated_segment(OemSegment(
        epochs_et_s=np.asarray(epochs), states_m=np.asarray(states) * _KM,
        object_name=meta.get("OBJECT_NAME", "UNKNOWN"),
        object_id=meta.get("OBJECT_DESIGNATOR", "UNKNOWN"),
        covariances=_covariances(cov, cov_data), center_name=traj["CENTER_NAME"],
        ref_frame=traj["TRAJ_REF_FRAME"], interpolation=traj.get("INTERPOLATION"),
        interpolation_degree=None if degree is None else int(degree),
        usable_start_et_s=tdb_calendar_to_et(traj["USEABLE_START_TIME"])
        if "USEABLE_START_TIME" in traj else None,
        usable_stop_et_s=tdb_calendar_to_et(traj["USEABLE_STOP_TIME"])
        if "USEABLE_STOP_TIME" in traj else None))
    return OcmMessage(version=version, header=header, metadata=meta, segment=segment,
                      epoch_tzero_et_s=tdb_calendar_to_et(meta["EPOCH_TZERO"]),
                      traj_basis=traj.get("TRAJ_BASIS", "DETERMINED").upper(),
                      cov_basis=None if cov is None else cov.get("COV_BASIS"),
                      states_km=np.asarray(states))
