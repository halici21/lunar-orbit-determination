"""Test-tier evidence for the desktop Arşiv: freshness, outcome and missing records."""
from datetime import datetime, timedelta, timezone

import pytest

from services.test_evidence import (STALE_AFTER, TRACKED_TIERS, TierEvidence, age_text, record_status,
                                    tier_evidence)
from styles.tokens import Status

NOW = datetime(2026, 12, 12, 18, 0, tzinfo=timezone.utc)
HEAD = "de3f9e8" + "0" * 33


def run(tier="commit", hours_ago=1.0, commit=HEAD, dirty=False, failed=0, exit_status=0, **extra):
    finished = (NOW - timedelta(hours=hours_ago)).isoformat()
    return {"schema": "lunar-od-test-run-v1", "source": "local", "tier": tier, "finished_at": finished,
            "commit": commit, "dirty": dirty, "passed": 10, "failed": failed, "errors": 0, "skipped": 1,
            "exit_status": exit_status, **extra}


def by_tier(evidence):
    return {item.tier: item for item in evidence}


def test_a_fresh_clean_pass_on_head_is_current_evidence():
    item = by_tier(tier_evidence([run()], NOW, HEAD))["commit"]
    assert item.status is Status.PASS and item.reasons == () and item.age == timedelta(hours=1)


def test_every_tracked_tier_without_a_record_is_unknown_never_a_pass():
    evidence = tier_evidence([], NOW, HEAD)
    assert [item.tier for item in evidence] == list(TRACKED_TIERS)
    assert {item.status for item in evidence} == {Status.UNKNOWN}
    assert all(item.reasons == ("kayıt yok",) and item.record is None for item in evidence)


def test_a_tier_not_run_for_more_than_three_days_is_stale():
    assert STALE_AFTER == timedelta(days=3)  # the owner's "birkaç gün", 2026-12-12
    just_inside = by_tier(tier_evidence([run(hours_ago=72)], NOW, HEAD))["commit"]
    assert just_inside.status is Status.PASS
    item = by_tier(tier_evidence([run(hours_ago=72.1)], NOW, HEAD))["commit"]
    assert item.status is Status.STALE and item.reasons == ("3 gün önce koşuldu (sınır 3 gün)",)


@pytest.mark.parametrize("record, reason", [
    (run(commit="a" * 40), "başka commit üzerinde (aaaaaaa)"),
    (run(dirty=True), "commit edilmemiş değişiklikle koşuldu"),
    (run(finished_at="not a time"), "bitiş zamanı okunamadı"),
    (run(finished_at="2026-12-12T17:00:00"), "bitiş zamanı okunamadı"),  # no time zone: not UTC-safe
])
def test_evidence_for_other_code_or_unreadable_time_is_stale(record, reason):
    item = by_tier(tier_evidence([record], NOW, HEAD))["commit"]
    assert item.status is Status.STALE and reason in item.reasons


def test_an_unreadable_current_commit_makes_every_record_stale():
    item = by_tier(tier_evidence([run()], NOW, None))["commit"]
    assert item.status is Status.STALE and item.reasons == ("güncel commit okunamadı",)


def test_a_failure_stays_a_failure_however_old_and_the_latest_run_wins():
    old_failure = run(hours_ago=200, failed=2, exit_status=1)
    assert by_tier(tier_evidence([old_failure], NOW, HEAD))["commit"].status is Status.FAIL
    evidence = by_tier(tier_evidence([run(hours_ago=5, failed=1, exit_status=1), run(hours_ago=1)], NOW, HEAD))
    assert evidence["commit"].status is Status.PASS
    interrupted = run(exit_status=2)
    assert record_status(interrupted) is Status.FAIL


def test_ci_records_and_untagged_or_unknown_tiers_are_not_tier_evidence():
    records = [run(source="ci"), run(tier=None), run(tier="random")]
    assert {item.status for item in tier_evidence(records, NOW, HEAD)} == {Status.UNKNOWN}


def test_inputs_are_validated():
    with pytest.raises(ValueError, match="timezone-aware"):
        tier_evidence([], NOW.replace(tzinfo=None), HEAD)
    with pytest.raises(ValueError, match="untracked"):
        TierEvidence("random", Status.UNKNOWN, None, (), None)
    with pytest.raises(ValueError, match="only then"):
        TierEvidence("commit", Status.PASS, None, (), None)
    with pytest.raises(ValueError, match="future"):
        age_text(timedelta(seconds=-1))


@pytest.mark.parametrize("seconds, text", [
    (0, "az önce"), (59, "az önce"), (60, "1 dk önce"), (3599, "59 dk önce"), (3600, "1 sa önce"),
    (86399, "23 sa önce"), (86400, "1 gün önce"), (3 * 86400 + 5, "3 gün önce"),
])
def test_age_text_boundaries(seconds, text):
    assert age_text(timedelta(seconds=seconds)) == text
