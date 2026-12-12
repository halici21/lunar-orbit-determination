"""Freshness of the recorded test tiers for the desktop Arşiv (test evidence).

``tests/conftest.py`` writes one record per pytest session (schema
``lunar-od-test-run-v1``); ``tools/run_tier.py`` passes the tier name in
``LUNAR_OD_TEST_TIER`` so the record says which tier it was. For every tracked tier
this module answers: when did it last run, on which commit, with which outcome, and is
that evidence stale. Evidence is stale when it is older than ``STALE_AFTER``, was
recorded on another commit than the current ``HEAD``, was recorded with uncommitted
changes, or when the current commit or the record time cannot be read. A missing
record is "kayıt yok", never a pass. Times are UTC.
"""
from __future__ import annotations

import subprocess
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

from styles.tokens import Status

__all__ = ["TRACKED_TIERS", "STALE_AFTER", "TierEvidence", "record_status", "tier_evidence", "age_text",
           "current_commit", "load_test_evidence"]

#: Tiers shown in the archive, in the order a change meets them (tools/run_tier.py).
TRACKED_TIERS = ("commit", "desktop", "pr", "nightly")
#: "Birkaç gün": the owner asked (2026-12-12) that tiers not run for a few days are flagged.
STALE_AFTER = timedelta(days=3)


@dataclass(frozen=True)
class TierEvidence:
    """Latest recorded run of one tier and its verdict."""

    tier: str
    status: Status
    record: Mapping[str, Any] | None
    reasons: tuple[str, ...]
    age: timedelta | None

    def __post_init__(self) -> None:
        if self.tier not in TRACKED_TIERS:
            raise ValueError(f"untracked test tier {self.tier!r}")
        if (self.record is None) != (self.status is Status.UNKNOWN):
            raise ValueError("a tier without a record is unknown, and only then")


def record_status(record: Mapping[str, Any]) -> Status:
    """PASS only for exit status 0 with no failed or erroring test."""
    failed = (record.get("failed") or 0) + (record.get("errors") or 0)
    return Status.PASS if record.get("exit_status") == 0 and failed == 0 else Status.FAIL


def tier_evidence(runs: Iterable[Mapping[str, Any]], now_utc: datetime,
                  head_commit: str | None) -> tuple[TierEvidence, ...]:
    """Evidence per tracked tier from local records; ``runs`` may be in any order."""
    if now_utc.tzinfo is None:
        raise ValueError("now_utc must be timezone-aware (UTC)")
    latest: dict[str, tuple[datetime | None, Mapping[str, Any]]] = {}
    for record in runs:
        tier = record.get("tier")
        if record.get("source") == "ci" or tier not in TRACKED_TIERS:
            continue
        finished = _parse_utc(record.get("finished_at"))
        held = latest.get(tier)
        if held is None or (finished is not None and (held[0] is None or finished > held[0])):
            latest[tier] = (finished, record)
    return tuple(_evidence(tier, latest.get(tier), now_utc, head_commit) for tier in TRACKED_TIERS)


def _evidence(tier: str, held: tuple[datetime | None, Mapping[str, Any]] | None, now_utc: datetime,
              head_commit: str | None) -> TierEvidence:
    if held is None:
        return TierEvidence(tier, Status.UNKNOWN, None, ("kayıt yok",), None)
    finished, record = held
    reasons = []
    age = None if finished is None else now_utc - finished
    if age is None:
        reasons.append("bitiş zamanı okunamadı")
    elif age > STALE_AFTER:
        reasons.append(f"{age_text(age)} koşuldu (sınır {STALE_AFTER.days} gün)")
    commit = str(record.get("commit") or "")
    if head_commit is None:
        reasons.append("güncel commit okunamadı")
    elif commit != head_commit:
        reasons.append(f"başka commit üzerinde ({commit[:7] or 'kayıt yok'})")
    if record.get("dirty"):
        reasons.append("commit edilmemiş değişiklikle koşuldu")
    outcome = record_status(record)
    status = Status.FAIL if outcome is Status.FAIL else Status.STALE if reasons else Status.PASS
    return TierEvidence(tier, status, record, tuple(reasons), age)


def age_text(age: timedelta) -> str:
    """Coarse Turkish age: ``"az önce"``, ``"12 dk önce"``, ``"5 sa önce"``, ``"3 gün önce"``."""
    seconds = age.total_seconds()
    if seconds < 0:
        raise ValueError("a record cannot finish in the future")
    if seconds < 60:
        return "az önce"
    if seconds < 3600:
        return f"{int(seconds // 60)} dk önce"
    if seconds < 86400:
        return f"{int(seconds // 3600)} sa önce"
    return f"{int(seconds // 86400)} gün önce"


def current_commit(root: Path) -> str | None:
    """``git rev-parse HEAD`` of ``root``; ``None`` when git cannot say (shown as unknown)."""
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, timeout=5)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() or None if out.returncode == 0 else None


def load_test_evidence(folder: Path, root: Path, cancel=lambda: False) -> tuple[tuple[dict, ...], str | None]:
    """Background job: the recorded runs (newest first) and the current commit of ``root``."""
    from services.archive_sources import load_test_runs
    return load_test_runs(folder, cancel), current_commit(root)


def _parse_utc(value: Any) -> datetime | None:
    if not isinstance(value, str):
        return None
    try:
        parsed = datetime.fromisoformat(value)
    except ValueError:
        return None
    return parsed.astimezone(timezone.utc) if parsed.tzinfo else None
