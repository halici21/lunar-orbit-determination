"""Top of the Karşılaştır page: the two trust headers and the alignment checklist (brief §9.4).

Shows what ``services.run_comparison`` already decided; nothing is judged here.
"""
from __future__ import annotations

from PyQt5.QtCore import Qt, QTimer, pyqtSignal
from PyQt5.QtGui import QResizeEvent
from PyQt5.QtWidgets import QFrame, QGridLayout, QHBoxLayout, QLabel, QPushButton, QSizePolicy, QVBoxLayout, QWidget

from services.comparison_alignment import Alignment, AlignmentRow
from services.run_comparison import RunComparison
from services.tracking_results import TrackingResults
from services.trust_panel import TrustSummary
from styles.tokens import SPACING_PX
from styles.workspace_light import set_role
from widgets.status_pill import StatusPill
from widgets.trust_views import TrustHeader

__all__ = ["AlignmentStrip", "ComparisonHeader", "RunCard", "run_caption"]

#: Below this width (px) the six checklist cells stand in two rows instead of one.
_ONE_ROW_WIDTH_PX = 1080


def _label(role: str, *, wrap: bool = True) -> QLabel:
    label = QLabel()
    label.setTextFormat(Qt.PlainText)
    label.setWordWrap(wrap)
    return set_role(label, role)


def run_caption(side: str, run: TrackingResults, median_m: float) -> str:
    """Three lines that identify one run: name, estimator with N and seed, median error (m) and success."""
    batch = run.metadata.get("record_kind") == "arc_solution"
    known = [r["operational_success"] for r in run.updates if r.get("operational_success") is not None]
    unknown = len(run.updates) - len(known)
    success = (f"Operasyonel başarı {sum(known)}/{len(known)} yay" if known else "Operasyonel başarı bilinmiyor")
    success += f" · {unknown} yay bilinmiyor" if unknown else ""
    estimator = run.metadata.get("estimator_type") or ("Bilinmiyor" if batch else "UKF")
    seed = run.metadata.get("seed")
    return (f"{side}  /  {run.name}\n{estimator.upper()} · N={len(run.updates)} · "
            f"Seed {'kayıt yok' if seed is None else seed}\n"
            f"Konum medyanı {median_m:.6g} m · {success if batch else 'UKF güncelleme kayıtları'}")


class RunCard(QFrame):
    """One side: which run it is, a way to open it, and its trust header once it is loaded."""
    open_requested = pyqtSignal()

    def __init__(self, side: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.side = side
        self.setObjectName("runSummary")
        layout = QVBoxLayout(self)
        layout.setSpacing(SPACING_PX[2])
        top = QHBoxLayout()
        self.caption = QLabel(f"{side}  /  Koşu seçilmedi")
        self.caption.setWordWrap(True)
        self.caption.setTextFormat(Qt.PlainText)
        self.caption.setTextInteractionFlags(Qt.TextSelectableByMouse)
        top.addWidget(self.caption, 1)
        self.open_button = QPushButton(f"{side} koşusunu Çözüm'de aç")
        self.open_button.clicked.connect(self.open_requested)
        top.addWidget(self.open_button, 0, Qt.AlignTop)
        layout.addLayout(top)
        self.trust = TrustHeader(columns=2)
        self.trust.hide()
        layout.addWidget(self.trust)
        layout.addStretch()  # the two cards keep the same rows when one is taller

    def set_run(self, run: TrackingResults, median_m: float, trust: TrustSummary) -> None:
        self.caption.setText(run_caption(self.side, run, median_m))
        self.caption.setToolTip(run.sources[0]["path"])
        self.trust.set_summary(trust)
        self.trust.setAccessibleName(f"{self.side} koşusunun güven özeti")
        self.trust.show()


class _AlignmentCell(QWidget):
    """Question, pill and the evidence in one short line; the rule is in the tooltip."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACING_PX[0])
        self.label = _label("readoutLabel", wrap=False)
        self.pill = StatusPill()
        self.detail = _label("readoutContext")
        layout.addWidget(self.label)
        layout.addWidget(self.pill, 0, Qt.AlignLeft)
        layout.addWidget(self.detail)
        layout.addStretch()
        # Six cells in a row must not hold the strip wide: it could then never take its second row.
        policy = self.sizePolicy()
        policy.setHorizontalPolicy(QSizePolicy.Ignored)
        self.setSizePolicy(policy)

    def set_row(self, row: AlignmentRow) -> None:
        self.label.setText(row.label)
        self.pill.set_status(row.status, rule=row.rule)
        self.detail.setText(row.detail)
        self.setToolTip(row.rule)
        self.setAccessibleName(f"{row.label}: {self.pill.text()}, {row.detail}")


class AlignmentStrip(QWidget):
    """The alignment checklist, always visible above the evidence tabs."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACING_PX[1])
        self.summary = _label("stateTitle")
        layout.addWidget(self.summary)
        self.remarks = _label("readoutContext")
        layout.addWidget(self.remarks)
        self._grid = QGridLayout()
        self._grid.setHorizontalSpacing(SPACING_PX[3])
        self._grid.setVerticalSpacing(SPACING_PX[2])
        layout.addLayout(self._grid)
        self.cells: list[_AlignmentCell] = []
        self._columns = 0

    def set_alignment(self, alignment: Alignment) -> None:
        while len(self.cells) < len(alignment.rows):
            self.cells.append(_AlignmentCell(self))
            self._columns = 0  # place the new cell
        for cell, row in zip(self.cells, alignment.rows, strict=True):
            cell.set_row(row)
        self.summary.setText(alignment.summary)
        lines = [*alignment.remarks]
        if alignment.uncovered:
            lines.append("listede olmayan farklar: " + ", ".join(alignment.uncovered))
        self.remarks.setText(" · ".join(lines))
        self.remarks.setVisible(bool(lines))
        self._arrange()

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        # Moving cells during the resize itself loses the layout request of the new arrangement.
        QTimer.singleShot(0, self._arrange)

    def _arrange(self) -> None:
        columns = len(self.cells) if self.width() >= _ONE_ROW_WIDTH_PX else (len(self.cells) + 1) // 2
        if columns == self._columns or not self.cells:
            return
        self._columns = columns
        for index, cell in enumerate(self.cells):
            self._grid.addWidget(cell, index // columns, index % columns)
        for column in range(len(self.cells)):
            self._grid.setColumnStretch(column, 1 if column < columns else 0)


class ComparisonHeader(QWidget):
    """The A and B cards side by side and the checklist under them."""
    open_requested = pyqtSignal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACING_PX[3])
        row = QHBoxLayout()
        row.setSpacing(SPACING_PX[3])
        self.cards = tuple(RunCard(side) for side in "AB")
        for index, card in enumerate(self.cards):
            card.open_requested.connect(lambda index=index: self.open_requested.emit(index))
            row.addWidget(card, 1)
        layout.addLayout(row)
        self.alignment = AlignmentStrip()
        self.alignment.hide()
        layout.addWidget(self.alignment)

    def set_comparison(self, comparison: RunComparison) -> None:
        medians = comparison.metrics["all"]["position_error_m"]
        for card, run, trust in zip(self.cards, (comparison.left, comparison.right), comparison.trust, strict=True):
            card.set_run(run, medians[card.side]["median"], trust)
        self.alignment.set_alignment(comparison.alignment)
        self.alignment.show()
