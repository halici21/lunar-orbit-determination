"""What a recorded run was computed with: SPICE kernels, Earth orientation and packages.

``<run>_run_provenance.json`` (``lunar_od.run_provenance``) lists the furnished kernels with
their SHA-256, the Earth orientation profile and the package versions. The file is optional:
tutorials, imported records and runs before that record have none, and ``None`` then means
"kayıt yok". A malformed file is an error.
"""
from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from services.tracking_results import ResultLoadError

__all__ = ["PROVENANCE_SUFFIX", "RunEnvironment", "load_run_environment"]

PROVENANCE_SUFFIX = "_run_provenance.json"
_MAX_BYTES = 1024 * 1024  # the record is kilobytes; refuse anything far larger


@dataclass(frozen=True)
class RunEnvironment:
    """Kernels as ``(file, SHA-256)`` in load order: for the same data SPICE uses the last one loaded."""
    kernels: tuple[tuple[str, str], ...]
    earth_orientation: str
    packages: tuple[tuple[str, str | None], ...]


def _environment(record: Mapping[str, Any]) -> RunEnvironment:
    kernels = tuple((str(kernel["file"]), str(kernel["sha256"])) for kernel in record["spice_kernels"])
    if not kernels:
        raise ValueError("spice_kernels is empty")
    packages = tuple(sorted((str(name), version) for name, version in record["packages"].items()))
    return RunEnvironment(kernels, str(record["earth_orientation"]["profile"]), packages)


def load_run_environment(result_path: Path, run_name: str) -> RunEnvironment | None:
    """Read the provenance of ``run_name`` beside ``result_path``; ``None`` when it has none."""
    path = Path(result_path).resolve().parent / f"{run_name}{PROVENANCE_SUFFIX}"
    if not path.is_file():
        return None
    if path.stat().st_size > _MAX_BYTES:
        raise ResultLoadError(f"{path.name}: 1 MB sınırını aşıyor.")
    try:
        return _environment(json.loads(path.read_text(encoding="utf-8-sig")))
    except (AttributeError, KeyError, OSError, TypeError, ValueError) as exc:
        raise ResultLoadError(f"{path.name}: koşu ortamı kaydı okunamadı: {exc!r}") from exc
