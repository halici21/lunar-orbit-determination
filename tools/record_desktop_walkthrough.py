"""Record a real Qt window and a real tutorial QProcess; no fabricated UI frames.

    python tools/record_desktop_walkthrough.py --output outputs/desktop-recording
    python tools/curate_walkthrough.py outputs/desktop-recording

The real ``MainWindow`` runs offscreen on an empty workspace below ``--output`` and on
settings in a file, so no run or setting of the user gets into the pictures. The recorder
stops when a visible text holds the name of the user's folder. The frame rate follows the
wall clock: the tutorial process takes its real time. The recorder adds only the caption in
the status bar, and it draws the open menu at its button, because a window picture does not
contain popup windows.

Needs ``imageio-ffmpeg`` (``requirements/release.txt``).
"""
from __future__ import annotations

import argparse
from collections.abc import Callable
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import sys
import time
from typing import TYPE_CHECKING

ROOT = Path(__file__).resolve().parents[1]
for _folder in (ROOT, ROOT / "desktop_app", ROOT / "tools"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import numpy as np  # noqa: E402

from capture_desktop_pages import isolate_settings  # noqa: E402

if TYPE_CHECKING:
    from PyQt5.QtGui import QPixmap
    from PyQt5.QtWidgets import QApplication, QMainWindow, QPlainTextEdit, QTextEdit

__all__ = ["DURATION_S", "FPS", "STEPS", "Recorder", "Step", "record"]

DURATION_S, FPS = 60, 12
SIZE_PX = (1440, 900)
VIDEO_NAME = "desktop-walkthrough.mp4"
OTHER_RESULT = "tutorial_seed_41001_ukf_updates.csv"
#: Files whose hashes the record holds besides the sources of ``source_identity``.
PRODUCERS = ("tools/record_desktop_walkthrough.py", "desktop_app/app.py", "examples/desktop_tutorial.py",
             "examples/benchmark_estimators.py")


@dataclass(frozen=True)
class Step:
    """One action of the walkthrough: the method ``Recorder.<name>``, not before ``at_s``."""

    at_s: float
    name: str
    caption: str

    def __post_init__(self) -> None:
        if not 0 <= self.at_s < DURATION_S:
            raise ValueError(f"{self.name}: {self.at_s} s is outside the recording")


STEPS: tuple[Step, ...] = (
    Step(2, "menu", "1 / Örnek menüsü: veri indirmeden sentetik eğitimi başlat"),
    Step(5, "run", "2 / Koşu: gerçek alt süreç, kayıtlı seed, SR-UKF güncellemeleri"),
    Step(13, "solution", "3 / Çözüm: güven başlığı, kayıtlı değerler ve eksik kayıtlar"),
    Step(19, "errors", "4 / Hata ve kovaryans: kayıtlı konum hatası"),
    Step(24, "consistency", "5 / Tutarlılık: NIS ve %95 aralığı"),
    Step(29, "details", "6 / Ayrıntılar: birimler, çerçeve, seed ve kaynak kimliği"),
    Step(35, "compare", "7 / Karşılaştır: iki gerçek koşu ve hizalama listesi"),
    Step(42, "charts", "8 / Aynı epokların hata grafikleri"),
    Step(47, "differences", "9 / Ayar farkları: seed değişti; eğitim, operasyonel doğrulama değildir"),
    Step(53, "archive", "Arşiv: koşular kayıtlı kalır ve yeniden açılır"),
)


class Recorder:
    """The window on its workspace, and one method for each step of ``STEPS``."""

    def __init__(self, app: QApplication) -> None:
        from PyQt5.QtWidgets import QLabel
        import app as desktop
        from styles.theme import C
        self.app = app
        self.result: Path | None = None
        self.window: QMainWindow = desktop.MainWindow()
        self.window.resize(*SIZE_PX)
        self.caption = QLabel("Lunar OD · gerçek uygulama, sentetik eğitim")
        self.caption.setStyleSheet(f"font-size:13px; font-weight:600; color:{C.NAV_ACTIVE_FG}; padding:0 8px;")
        self.window.statusBar.insertPermanentWidget(0, self.caption, 1)
        self.window.show()

    def ready(self, step: Step) -> bool:
        """Whether the result that ``step`` shows is loaded."""
        console, comparison = (self.window._pages.get(name) for name in ("console", "comparison"))
        if step.name == "solution":
            self.result = self.window._pages["run_monitor"]._result_path
            return self.result is not None
        if step.name in ("errors", "consistency", "details"):
            return console.result is not None
        if step.name in ("charts", "differences", "archive"):
            return comparison.comparison is not None
        return True

    # -- steps ---------------------------------------------------------
    def menu(self) -> None:
        menu = self.window.examplesButton.menu()
        menu.popup(self.window.examplesButton.mapToGlobal(self.window.examplesButton.rect().bottomLeft()))
        menu.setActiveAction(menu.actions()[0])

    def run(self) -> None:
        menu = self.window.examplesButton.menu()
        menu.hide()
        menu.actions()[0].trigger()

    def solution(self) -> None:
        self.window.open_in_result_console(self.result)

    def errors(self) -> None:
        _show_tab(self.window._pages["console"].view_tabs, "Hata ve kovaryans")

    def consistency(self) -> None:
        _show_tab(self.window._pages["console"].view_tabs, "Tutarlılık")

    def details(self) -> None:
        self.window.open_result_details()

    def compare(self) -> None:
        self.window.navigate("comparison")
        page = self.window._pages["comparison"]
        page.variable.setCurrentIndex(page.variable.findData("measurement_seed"))
        self.window.compare_runs(self.result, self.result.with_name(OTHER_RESULT))

    def charts(self) -> None:
        self._scroll_to_end()

    def differences(self) -> None:
        _show_tab(self.window._pages["comparison"].tabs, "Ayarlar ve kaynaklar")
        self._scroll_to_end()

    def archive(self) -> None:
        self.window.navigate("archive")

    def _scroll_to_end(self) -> None:
        bar = self.window.pageScroll.verticalScrollBar()
        bar.setValue(bar.maximum())

    # -- pictures ------------------------------------------------------
    def picture(self) -> QPixmap:
        """The window, with its open menu drawn at the button that opened it."""
        from PyQt5.QtCore import QPoint
        from PyQt5.QtGui import QPainter
        picture = self.window.grab()
        button = self.window.examplesButton
        menu = button.menu()
        if menu.isVisible():
            corner = button.mapTo(self.window, button.rect().bottomRight())
            painter = QPainter(picture)
            painter.drawPixmap(QPoint(corner.x() - menu.width(), corner.y() + 4), menu.grab())
            painter.end()
        return picture


def _shown_text(editor: QPlainTextEdit | QTextEdit) -> str:
    """The part of a text field that its viewport shows."""
    from PyQt5.QtGui import QTextCursor
    area = editor.viewport().rect()
    cursor = editor.cursorForPosition(area.topLeft())
    cursor.setPosition(editor.cursorForPosition(area.bottomRight()).position(), QTextCursor.KeepAnchor)
    return cursor.selectedText()


def _refuse_user_folder(window: QMainWindow) -> None:
    """Stop when a visible label, field, log or button shows the name of the user's folder."""
    from PyQt5.QtWidgets import QAbstractButton, QLabel, QLineEdit, QPlainTextEdit, QTextEdit, QWidget
    user = Path.home().name.lower()
    for widget in window.findChildren(QWidget):
        if not widget.isVisible():
            continue
        if isinstance(widget, (QAbstractButton, QLabel, QLineEdit)):
            text = widget.text()
        elif isinstance(widget, (QPlainTextEdit, QTextEdit)):
            text = _shown_text(widget)
        else:
            continue
        if user in text.lower():
            raise RuntimeError(f"{type(widget).__name__} {widget.objectName()!r} shows the user's folder: {text[:200]}")


def _show_tab(tabs: object, name: str) -> None:
    names = [tabs.tabText(index).split(" (")[0] for index in range(tabs.count())]
    tabs.setCurrentIndex(names.index(name))


def _rgb(picture: QPixmap) -> np.ndarray:
    from PyQt5.QtGui import QImage
    image = picture.toImage().convertToFormat(QImage.Format_RGB888)
    bits = image.bits()
    bits.setsize(image.height() * image.bytesPerLine())
    rows = np.frombuffer(bits, dtype=np.uint8).reshape(image.height(), image.bytesPerLine())
    return rows[:, :image.width() * 3].copy()  # the image frees its memory on return


def _stage_workspace(folder: Path) -> None:
    """Make the empty ``folder/results`` this process's workspace; call it before the first page import."""
    results = folder / "results"
    results.mkdir(parents=True)
    import services.project_paths as project_paths
    project_paths.RESULTS_DIR = results
    import services.archive_sources as archive_sources
    archive_sources.PYTHON_PORT = folder  # Arşiv › Raporlar also lists the study results of the checkout


def _application() -> QApplication:
    """The styled application, offscreen and with motion on."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    os.environ["LUNAR_OD_MOTION"] = "1"
    if os.name == "nt":
        os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"))
    from PyQt5.QtGui import QFont
    from PyQt5.QtWidgets import QApplication
    from desktop_app.main import _load_stylesheet
    app = QApplication.instance() or QApplication([])
    app.setFont(QFont("Segoe UI", 10))
    _load_stylesheet(app)
    return app


def _play(recorder: Recorder, write: Callable[[np.ndarray], None], output: Path) -> None:
    """Run the steps at their times and write one picture per frame, on the wall clock."""
    waiting = list(STEPS)
    started = time.monotonic()
    for frame in range(DURATION_S * FPS):
        if waiting and frame / FPS >= waiting[0].at_s and recorder.ready(waiting[0]):
            step = waiting.pop(0)
            getattr(recorder, step.name)()
            recorder.caption.setText(step.caption)
        recorder.app.processEvents()
        _refuse_user_folder(recorder.window)
        picture = recorder.picture()
        write(_rgb(picture))
        if frame % (FPS // 2) == 0:
            picture.save(str(output / "frames" / f"{frame / FPS:04.1f}s.png"))
        while time.monotonic() < started + (frame + 1) / FPS:
            recorder.app.processEvents()
            time.sleep(0.002)
    if waiting:
        raise RuntimeError(f"steps that did not run: {[step.name for step in waiting]}")


def _report(video: Path, results: tuple[Path, Path]) -> dict[str, object]:
    from examples.quickstart_od import source_identity
    source = source_identity()
    source["source_sha256"].update({name: _sha256(ROOT / name) for name in PRODUCERS})
    return {"schema": "lunar-od-desktop-recording-v1", "duration_s": DURATION_S, "fps": FPS,
            "capture": "Actual Qt widget rendering, offscreen platform; annotations are the recording footer, "
                       "and the open menu is drawn at its button",
            "execution": "Real QProcess and scientific estimators, no mocked result values",
            "result_sources": [str(path) for path in results],
            "steps": [step.name for step in STEPS], "video_sha256": _sha256(video), "source": source,
            "result_sha256": {path.name: _sha256(path) for path in results}}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(output: Path) -> dict[str, object]:
    """Record the walkthrough into the new folder ``output`` and write ``recording.json``."""
    import imageio_ffmpeg
    output.mkdir(parents=True, exist_ok=False)
    (output / "frames").mkdir()
    isolate_settings(output / "recording-settings.ini")
    _stage_workspace(output / "workspace")
    recorder = Recorder(_application())
    video = output / VIDEO_NAME
    writer = imageio_ffmpeg.write_frames(str(video), SIZE_PX, fps=FPS, codec="libx264", pix_fmt_in="rgb24",
                                         pix_fmt_out="yuv420p", macro_block_size=1,
                                         output_params=["-crf", "23", "-movflags", "+faststart"])
    writer.send(None)
    try:
        _play(recorder, writer.send, output)
    finally:
        writer.close()
        recorder.window.close()
        recorder.app.processEvents()
    report = _report(video, (recorder.result, recorder.result.with_name(OTHER_RESULT)))
    (output / "recording.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Recorded {video}: all workflow stages verified", flush=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, default=Path("outputs/desktop-recording"))
    record(parser.parse_args().output.resolve())
