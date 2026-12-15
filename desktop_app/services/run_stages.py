"""Stage events of a desktop scenario job (desktop design brief §9.2, work package D4).

The job process (``desktop_app/scenario_job.py``) prints one ``LUNAR_OD_STAGE`` line
per event on stdout; the Koşu page parses them and never infers a stage from elapsed
time. Two kinds exist:

* ``stage``: the job entered a stage (``kernels`` → ``measurements`` → ``solve`` →
  ``report``); ``solve`` and ``report`` carry the arc count.
* ``arc``: arc ``index`` of ``count`` finished. ``value`` is the quantity the estimator
  reports for that arc: the final batch cost for BLS-LM and SRIF (dimensionless,
  accepted data plus explicit prior), the normalized mean NIS for SR-UKF (expected
  value 1 for a consistent filter; Bar-Shalom et al. 2001, §5.4,
  ``barshalom2001estimation``). It is ``None`` when the estimator reported a non-finite
  number.

The module imports no Qt so the job process can format events with it.
"""
from __future__ import annotations

import json
import math
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

__all__ = [
    "STAGE_PREFIX", "STAGE_SCHEMA", "STAGES", "STAGE_LABELS", "StageEvent", "ArcEvent", "StageTracker",
    "QUANTITY_LABELS", "format_stage_event", "format_arc_event", "parse_stage_line", "arc_quantity",
    "partial_results",
]

STAGE_PREFIX = "LUNAR_OD_STAGE "
STAGE_SCHEMA = "lunar-od-stage-v1"
#: Stages in the order the job passes them.
STAGES: tuple[str, ...] = ("kernels", "measurements", "solve", "report")
STAGE_LABELS: Mapping[str, str] = {
    "kernels": "Kernel yükleme", "measurements": "Ölçüm üretimi", "solve": "Yay çözümü", "report": "Rapor",
}
#: Per-arc quantity → axis label.
QUANTITY_LABELS: Mapping[str, str] = {
    "final_cost": "Yay sonu maliyeti (boyutsuz)",
    "normalized_mean_nis": "Normalize ortalama NIS (beklenen 1)",
}
_ESTIMATOR_QUANTITY: Mapping[str, str] = {"bls_lm": "final_cost", "srif": "final_cost", "ukf": "normalized_mean_nis"}


def arc_quantity(estimator_type: str) -> str:
    """The per-arc quantity ``estimator_type`` reports."""
    try:
        return _ESTIMATOR_QUANTITY[estimator_type]
    except KeyError:
        raise ValueError(f"no per-arc quantity for estimator {estimator_type!r}") from None


@dataclass(frozen=True)
class StageEvent:
    stage: str
    arc_count: int | None = None

    def __post_init__(self) -> None:
        if self.stage not in STAGES:
            raise ValueError(f"unknown stage {self.stage!r}")
        needs_count = self.stage in ("solve", "report")
        if needs_count != (self.arc_count is not None):
            raise ValueError(f"stage {self.stage!r} {'needs' if needs_count else 'takes no'} arc count")
        if self.arc_count is not None and (isinstance(self.arc_count, bool) or self.arc_count < 1):
            raise ValueError("arc count must be a positive integer")


@dataclass(frozen=True)
class ArcEvent:
    index: int
    count: int
    quantity: str
    value: float | None
    iterations: int
    stop_reason: str

    def __post_init__(self) -> None:
        if not 0 <= self.index < self.count:
            raise ValueError(f"arc index {self.index} outside 0..{self.count - 1}")
        if self.quantity not in QUANTITY_LABELS:
            raise ValueError(f"unknown arc quantity {self.quantity!r}")
        if self.value is not None and not math.isfinite(self.value):
            raise ValueError("arc value must be finite or None")
        if self.iterations < 0:
            raise ValueError("iterations must not be negative")


def _line(payload: dict) -> str:
    return STAGE_PREFIX + json.dumps({"schema": STAGE_SCHEMA, **payload}, allow_nan=False, ensure_ascii=False)


def format_stage_event(stage: str, arc_count: int | None) -> str:
    event = StageEvent(stage, arc_count)
    return _line({"kind": "stage", "stage": event.stage, "arc_count": event.arc_count})


def format_arc_event(index: int, count: int, estimator_type: str, arc_result: object) -> str:
    """One finished arc of ``lunar_od.scenarios.run_batch_arc_sequence`` as an event line."""
    quantity = arc_quantity(estimator_type)
    raw = arc_result.stats.final_cost if quantity == "final_cost" else arc_result.ukf_normalized_mean_nis
    value = float(raw) if math.isfinite(float(raw)) else None
    event = ArcEvent(index, count, quantity, value, int(arc_result.stats.iterations), str(arc_result.stop_reason))
    return _line({"kind": "arc", "index": event.index, "count": event.count, "quantity": event.quantity,
                  "value": event.value, "iterations": event.iterations, "stop_reason": event.stop_reason})


def parse_stage_line(line: str) -> StageEvent | ArcEvent | None:
    """The event on ``line``; ``None`` for an ordinary log line. A malformed event raises ``ValueError``."""
    if not line.startswith(STAGE_PREFIX):
        return None
    try:
        data = json.loads(line.removeprefix(STAGE_PREFIX))
        if not isinstance(data, dict) or data.get("schema") != STAGE_SCHEMA:
            raise ValueError(f"stage event schema is not {STAGE_SCHEMA}")
        if data.get("kind") == "stage":
            return StageEvent(data["stage"], data["arc_count"])
        if data.get("kind") == "arc":
            return ArcEvent(int(data["index"]), int(data["count"]), str(data["quantity"]),
                            None if data["value"] is None else float(data["value"]),
                            int(data["iterations"]), str(data["stop_reason"]))
        raise ValueError(f"unknown stage event kind {data.get('kind')!r}")
    except (json.JSONDecodeError, KeyError, TypeError) as exc:
        raise ValueError(f"malformed stage event: {exc}") from exc


@dataclass
class StageTracker:
    """Where a job is, from its events only. Events out of order raise ``ValueError``."""
    stage: str | None = None
    arc_count: int | None = None
    arcs: list[ArcEvent] = field(default_factory=list)

    def apply(self, event: StageEvent | ArcEvent) -> None:
        if isinstance(event, StageEvent):
            self._enter(event)
        else:
            self._finish_arc(event)

    def _enter(self, event: StageEvent) -> None:
        current = -1 if self.stage is None else STAGES.index(self.stage)
        if STAGES.index(event.stage) != current + 1:
            raise ValueError(f"stage {event.stage!r} cannot follow {self.stage!r}")
        if event.stage == "report" and (event.arc_count != self.arc_count or len(self.arcs) != self.arc_count):
            raise ValueError("report stage before every arc finished")
        self.stage = event.stage
        if event.arc_count is not None:
            self.arc_count = event.arc_count

    def _finish_arc(self, event: ArcEvent) -> None:
        if self.stage != "solve" or event.count != self.arc_count or event.index != len(self.arcs):
            raise ValueError(f"arc {event.index + 1}/{event.count} out of order")
        if self.arcs and event.quantity != self.arcs[0].quantity:
            raise ValueError("arc quantity changed within one run")
        self.arcs.append(event)

    @property
    def arcs_done(self) -> int:
        return len(self.arcs)


def partial_results(folder: Path) -> tuple[str, ...]:
    """Names of the files a stopped job left in its folder, for the failure and cancel states."""
    if not folder.is_dir():
        return ()
    return tuple(sorted(path.name for path in folder.iterdir() if path.is_file()))
