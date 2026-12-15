"""Arşiv › Test koşuları shows every tier's latest verdict and runs a stale tier on Koşu."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from datetime import datetime, timedelta, timezone
from unittest.mock import patch

import pytest
from PyQt5.QtCore import QSettings
from PyQt5.QtWidgets import QApplication

from app import MainWindow
from services.test_evidence import TRACKED_TIERS
from styles.tokens import Status
from widgets.archive_test_runs import ArchiveTestRuns
from widgets.tier_evidence_strip import TierEvidenceStrip, evidence_summary
from services.test_evidence import tier_evidence

HEAD = "1" * 40


def record(tier, hours_ago, **extra):
    finished = datetime.now(timezone.utc) - timedelta(hours=hours_ago)
    return {"schema": "lunar-od-test-run-v1", "source": "local", "tier": tier, "finished_at": finished.isoformat(),
            "commit": HEAD, "dirty": False, "passed": 1731, "failed": 0, "errors": 0, "skipped": 13,
            "exit_status": 0, "args": ["-m", "x"], **extra}


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


def test_strip_shows_pass_stale_fail_and_missing_tiers(app, qtbot):
    page = ArchiveTestRuns()
    qtbot.addWidget(page)
    runs = (record("commit", 1), record("desktop", 100), record("pr", 2, failed=3, exit_status=1))
    page._job_ready(page._generation, (runs, HEAD))
    pills = {tier: pill.text() for tier, pill in page.tiers.pills.items()}
    assert pills == {"commit": "✓ Geçti", "desktop": "↺ Eski", "pr": "✕ Kaldı", "nightly": "– Kayıt yok"}
    assert "4 gün önce koşuldu" in page.tiers.pills["desktop"].toolTip()
    assert page.tiers.summaries["commit"].text().startswith("1 sa önce · 1731 geçti, 0 başarısız, 13 atlandı")
    assert page.tiers.summaries["nightly"].text().startswith("Kayıt yok")
    assert [page.tiers.buttons[t].property("primary") for t in TRACKED_TIERS] == [False, True, True, True]
    # The table names the tier instead of "tüm paket" for a tier run.
    assert page.model.data(page.model.index(0, len(page.model.COLUMNS) - 1)) == "commit kademesi"


def test_summary_of_a_record_without_time_or_commit_says_so(app):
    item = tier_evidence([record("commit", 1, finished_at=None, commit=None)], datetime.now(timezone.utc), HEAD)[0]
    assert item.status is Status.STALE
    assert evidence_summary(item).startswith("zaman kayıt yok") and "commit kayıt yok" in evidence_summary(item)


def test_strip_running_state_is_validated(app, qtbot):
    strip = TierEvidenceStrip()
    qtbot.addWidget(strip)
    strip.set_running("desktop")
    assert not any(b.isEnabled() for b in strip.buttons.values())
    assert strip.buttons["desktop"].text() == "Çalışıyor…"
    strip.set_running(None)
    assert all(b.isEnabled() and b.text() == "Çalıştır" for b in strip.buttons.values())
    with pytest.raises(ValueError, match="untracked"):
        strip.set_running("random")


def test_run_button_starts_the_tier_on_kosu_and_refuses_while_a_job_runs(app, qtbot, tmp_path):
    with patch("app.QSettings", return_value=QSettings(str(tmp_path / "t.ini"), QSettings.IniFormat)):
        window = MainWindow()
    qtbot.addWidget(window)
    window.navigate("archive")
    tests_tab = window._pages["archive"].test_runs
    runner = window._ensure_page("run_monitor")
    with patch.object(runner, "preset_script") as preset:
        tests_tab.tiers.buttons["desktop"].click()
    script, = preset.call_args.args
    assert script.replace("\\", "/").endswith("tools/run_tier.py")
    assert preset.call_args.kwargs == {"extra_args": ["desktop"], "auto_start": True}
    assert window._active_page == "run_monitor" and tests_tab._requested_tier == "desktop"
    assert tests_tab.tiers.buttons["commit"].isEnabled() is False
    with patch.object(type(runner._worker), "is_running", new=property(lambda self: True)):
        assert window.run_test_tier("commit") is False
        assert "Önce çalışan koşu bitmeli" in window.drawer.messages.toPlainText()
    tests_tab.on_shown()  # the tier finished (no job runs): buttons come back
    assert tests_tab._requested_tier is None and tests_tab.tiers.buttons["commit"].isEnabled()
