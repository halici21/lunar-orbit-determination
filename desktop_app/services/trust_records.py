"""Optional evidence files beside a recorded run: solver convergence and per-pass residuals.

A run folder may hold, next to ``<run>_arc_solutions.csv`` or ``<run>_ukf_updates.csv``:

``<run>_convergence.csv``
    One row per batch iteration: ``iteration`` (1, 2, …), ``cost`` (weighted sum of squared
    residuals, dimensionless), ``rms_m`` (post-iteration range residual RMS, m), ``lam``
    (Levenberg–Marquardt damping, dimensionless, may be empty), ``pos_step_m`` (position
    correction norm, m, may be empty).
``<run>_pass_residuals.csv``
    One row per tracking pass: ``pass_id``, ``station_id``, ``measurement`` (e.g. ``range``),
    ``n`` (count), ``mean``, ``rms`` and ``unit`` of the post-fit residual, and an optional
    ``sigma`` (the recorded 1σ measurement noise in the same unit).

Both are display records written by the producer; the desktop reads them and never
recomputes them. A missing file means "kayıt yok"; a malformed file is an error.
"""
from __future__ import annotations

import csv
import math
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from services.tracking_results import LoadCancelled, ResultLoadError

__all__ = ["CONVERGENCE_SUFFIX", "PASS_RESIDUALS_SUFFIX", "Iteration", "PassResidual", "TrustRecords",
           "load_trust_records"]

CONVERGENCE_SUFFIX = "_convergence.csv"
PASS_RESIDUALS_SUFFIX = "_pass_residuals.csv"
_MAX_BYTES = 4 * 1024 * 1024  # a convergence or pass table is kilobytes; refuse anything far larger


@dataclass(frozen=True)
class Iteration:
    iteration: int
    cost: float
    rms_m: float
    lam: float | None
    pos_step_m: float | None


@dataclass(frozen=True)
class PassResidual:
    pass_id: int
    station_id: str
    measurement: str
    n: int
    mean: float
    rms: float
    unit: str
    sigma: float | None

    def __post_init__(self) -> None:
        if self.n < 1 or self.rms < 0 or not self.unit.strip() or not self.measurement.strip():
            raise ValueError(f"pass {self.pass_id}: n ≥ 1, rms ≥ 0, unit and measurement are required")
        if self.sigma is not None and self.sigma <= 0:
            raise ValueError(f"pass {self.pass_id}: sigma must be positive")


@dataclass(frozen=True)
class TrustRecords:
    convergence: tuple[Iteration, ...]
    passes: tuple[PassResidual, ...]
    sources: tuple[str, ...]


def _rows(path: Path, required: tuple[str, ...], cancel: Callable[[], bool]):
    if path.stat().st_size > _MAX_BYTES:
        raise ResultLoadError(f"{path.name}: {_MAX_BYTES // (1024 * 1024)} MB sınırını aşıyor.")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [name for name in required if name not in (reader.fieldnames or ())]
        if missing:
            raise ResultLoadError(f"{path.name}: eksik sütun {', '.join(missing)}.")
        for line, row in enumerate(reader, start=2):
            if cancel():
                raise LoadCancelled()
            yield line, row


def _number(row: dict, key: str, path: Path, line: int, *, optional: bool = False,
            nonnegative: bool = False) -> float | None:
    text = (row.get(key) or "").strip()
    if not text and optional:
        return None
    try:
        value = float(text)
    except ValueError:
        raise ResultLoadError(f"{path.name}, satır {line}: {key} sayı değil.") from None
    if not math.isfinite(value) or (nonnegative and value < 0):
        raise ResultLoadError(f"{path.name}, satır {line}: {key} geçersiz ({text}).")
    return value


def _convergence(path: Path, cancel: Callable[[], bool]) -> tuple[Iteration, ...]:
    rows = []
    for line, row in _rows(path, ("iteration", "cost", "rms_m"), cancel):
        number = _number(row, "iteration", path, line)
        if number != len(rows) + 1:
            raise ResultLoadError(f"{path.name}, satır {line}: yinelemeler 1'den başlayıp birer artmalı.")
        rows.append(Iteration(int(number), _number(row, "cost", path, line, nonnegative=True),
                              _number(row, "rms_m", path, line, nonnegative=True),
                              _number(row, "lam", path, line, optional=True, nonnegative=True),
                              _number(row, "pos_step_m", path, line, optional=True, nonnegative=True)))
    if not rows:
        raise ResultLoadError(f"{path.name}: yineleme kaydı yok.")
    return tuple(rows)


def _passes(path: Path, cancel: Callable[[], bool]) -> tuple[PassResidual, ...]:
    rows, seen = [], set()
    for line, row in _rows(path, ("pass_id", "station_id", "measurement", "n", "mean", "rms", "unit"), cancel):
        pass_id = _number(row, "pass_id", path, line)
        count = _number(row, "n", path, line)
        if pass_id != int(pass_id) or count != int(count) or (int(pass_id), row["measurement"]) in seen:
            raise ResultLoadError(f"{path.name}, satır {line}: geçersiz ya da yinelenen geçiş.")
        seen.add((int(pass_id), row["measurement"]))
        try:
            rows.append(PassResidual(int(pass_id), row["station_id"].strip(), row["measurement"].strip(), int(count),
                                     _number(row, "mean", path, line), _number(row, "rms", path, line),
                                     row["unit"].strip(), _number(row, "sigma", path, line, optional=True)))
        except ValueError as exc:
            raise ResultLoadError(f"{path.name}, satır {line}: {exc}") from None
    if not rows:
        raise ResultLoadError(f"{path.name}: geçiş kaydı yok.")
    return tuple(rows)


def load_trust_records(result_path: Path, run_name: str, cancel: Callable[[], bool] = lambda: False) -> TrustRecords:
    """Read the optional evidence files of the run ``run_name`` in the folder of ``result_path``."""
    folder = Path(result_path).resolve().parent
    convergence_path = folder / f"{run_name}{CONVERGENCE_SUFFIX}"
    passes_path = folder / f"{run_name}{PASS_RESIDUALS_SUFFIX}"
    convergence = _convergence(convergence_path, cancel) if convergence_path.is_file() else ()
    passes = _passes(passes_path, cancel) if passes_path.is_file() else ()
    sources = tuple(str(p) for p in (convergence_path, passes_path) if p.is_file())
    return TrustRecords(convergence, passes, sources)
