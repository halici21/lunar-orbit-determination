"""One-line run context under the page title (design brief §5.2).

The bar names the run that the workflow pages are about: run, estimator, epoch with its
time scale, frame, seed and code version. Every value comes from the loaded result's
recorded metadata; a value that was not recorded reads "kayıt yok" and is never filled
with a default. Activating the bar opens the run details.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

from PyQt5.QtCore import Qt, pyqtSignal
from PyQt5.QtWidgets import QPushButton, QSizePolicy, QWidget

from styles.motion import fade_in
from styles.workspace_light import set_role

__all__ = ["NOT_RECORDED", "NO_RUN_TEXT", "RunContext", "context_from_metadata", "ContextBar"]

NOT_RECORDED = "kayıt yok"
NO_RUN_TEXT = "Açık sonuç yok · Arşivden ya da Örnek menüsünden bir koşu açın"

#: Sentinels the result loader writes for a field the manifest did not record.
_UNRECORDED = (None, "", "Bilinmiyor")
_ESTIMATORS = {"bls_lm": "BLS-LM", "srif": "SRIF", "ukf": "SR-UKF"}


@dataclass(frozen=True)
class RunContext:
    """Recorded identity of one run; ``None`` means the run did not record the field."""

    run: str
    estimator: str | None = None
    epoch: str | None = None
    time_scale: str | None = None
    frame: str | None = None
    seed: int | None = None
    commit: str | None = None
    working_tree_dirty: bool | None = None

    def __post_init__(self) -> None:
        if not self.run:
            raise ValueError("a run context needs the run name")
        if self.seed is not None and (isinstance(self.seed, bool) or not isinstance(self.seed, int)):
            raise ValueError(f"seed must be an integer or None, got {self.seed!r}")

    def fields(self) -> tuple[tuple[str, str], ...]:
        """(label, display text) pairs in bar order."""
        return (
            ("Koşu", self.run),
            ("Kestirici", _ESTIMATORS.get(self.estimator or "", self.estimator) or NOT_RECORDED),
            ("Epok", self._epoch_text()),
            ("Çerçeve", self.frame or NOT_RECORDED),
            ("Seed", NOT_RECORDED if self.seed is None else str(self.seed)),
            ("Commit", self._commit_text()),
        )

    def text(self) -> str:
        return " · ".join(f"{label}: {value}" for label, value in self.fields())

    def _epoch_text(self) -> str:
        if self.epoch is None:
            return NOT_RECORDED
        if self.time_scale is None:
            return f"{self.epoch} (zaman ölçeği {NOT_RECORDED})"
        return self.epoch if self.epoch.endswith(self.time_scale) else f"{self.epoch} {self.time_scale}"

    def _commit_text(self) -> str:
        if self.commit is None:
            return NOT_RECORDED
        state = {False: "temiz", True: "yerel değişiklik var", None: f"çalışma ağacı {NOT_RECORDED}"}
        return f"{self.commit[:7]} ({state[self.working_tree_dirty]})"


def context_from_metadata(run: str, metadata: Mapping[str, Any]) -> RunContext:
    """Build the context from a loaded result's metadata without inventing values."""
    def recorded(key: str) -> Any:
        value = metadata.get(key)
        return None if value in _UNRECORDED else value
    seed = recorded("seed")
    dirty = metadata.get("working_tree_dirty")
    return RunContext(
        run=run, estimator=recorded("estimator_type"), epoch=recorded("epoch"),
        time_scale=recorded("time_scale"), frame=recorded("frame"),
        seed=seed if isinstance(seed, int) and not isinstance(seed, bool) else None,
        commit=recorded("commit"), working_tree_dirty=dirty if isinstance(dirty, bool) else None)


class ContextBar(QPushButton):
    """Flat, focusable bar; ``activated`` fires when a run is shown and the bar is used."""

    activated = pyqtSignal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        set_role(self, "contextBar")
        self.setFlat(True)
        self.setCursor(Qt.PointingHandCursor)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.context: RunContext | None = None
        self._full_text = NO_RUN_TEXT
        self.clicked.connect(self._activate)
        self.set_context(None)

    def set_context(self, context: RunContext | None) -> None:
        changed = context != self.context
        self.context = context
        self._full_text = NO_RUN_TEXT if context is None else context.text()
        self.setEnabled(context is not None)
        self.setAccessibleName("Etkin koşu bağlamı: " + self._full_text)
        self.setToolTip(self._full_text if context is None else
                        "\n".join(f"{k}: {v}" for k, v in context.fields()) + "\n\nAyrıntıları açmak için seçin.")
        self._elide()
        if changed:
            fade_in(self)

    def full_text(self) -> str:
        return self._full_text

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt override
        super().resizeEvent(event)
        self._elide()

    def _elide(self) -> None:
        width = max(self.width() - 16, 40)  # 8 px padding each side in the stylesheet
        self.setText(self.fontMetrics().elidedText(self._full_text, Qt.ElideRight, width))

    def _activate(self) -> None:
        if self.context is not None:
            self.activated.emit()
