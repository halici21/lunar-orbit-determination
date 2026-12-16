"""Çözüm page: the tutorial record and the LRO record render every tab or say "kayıt yok" (brief §10, D3)."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from pathlib import Path

import pytest
from PyQt5.QtWidgets import QApplication

from controllers.tracking_console_controller import TrackingConsoleController
from tests.test_tracking_console import wait_until

DATA = Path(__file__).resolve().parents[1] / "docs/media/desktop/data"
TABS = ["Hata ve kovaryans", "Artıklar", "Tutarlılık", "Yakınsama", "Yörünge", "Kayıtlar", "Ürünler"]


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


def opened(app, qtbot, path):
    page = TrackingConsoleController()
    qtbot.addWidget(page)
    page.open_result(path)
    wait_until(app, lambda: page.result is not None, timeout=15)
    return page


def test_tab_order_follows_the_brief(app, qtbot):
    page = TrackingConsoleController()
    qtbot.addWidget(page)
    assert [page.view_tabs.tabText(i) for i in range(page.view_tabs.count())] == TABS
    assert not page.trust_header.isVisible() and page.provenance.text() == "Köken · açık sonuç yok"


def test_tutorial_record_fills_what_it_holds(app, qtbot):
    page = opened(app, qtbot, DATA / "tutorial_seed_41000_ukf_updates.csv")
    header = page.trust_header
    assert header.hero.value.text() == "–" and header.hero.context.text() == "Bu kayıtta kovaryans yok"
    assert [t.pill.text() for t in header.tiles] == ["– Kayıt yok", "– Kayıt yok", "✓ Geçti", "– Kayıt yok"]
    assert header.tiles[2].value.text() == "3.03"
    assert not page.residuals_view.has_content and page.consistency_view.has_content
    assert not page.convergence_view.has_content
    assert "Ortalama NIS 3.031" in page.consistency_view.verdict.text()
    assert page.provenance.text().startswith("Köken · tutorial_seed_41000 · üretici ")


def test_a_result_of_this_workspace_shows_no_user_folder(app, qtbot, monkeypatch):
    import services.project_paths as project_paths
    path = DATA / "tutorial_seed_41000_ukf_updates.csv"
    monkeypatch.setattr(project_paths, "RESULTS_DIR", DATA)
    page = opened(app, qtbot, path)
    assert page.provenance.text().endswith(f"· {DATA.name}") and str(path) in page.provenance.toolTip()
    assert page.path_label.text() == str(Path(DATA.name, path.name)) and page.path_label.toolTip() == str(path)


def test_plot_axes_keep_the_unit_of_their_label(app, qtbot):
    """pyqtgraph would show 0.5 h as "500 (x0.001)"."""
    from widgets.run_stages import ArcChart
    from widgets.time_plot import TimePlot
    from widgets.trust_views import ConsistencyView, ResidualsView
    views = [view() for view in (ConsistencyView, ResidualsView, ArcChart)]
    plots = [view.plot for view in views] + [TimePlot("Konum hatası", "m")]
    for widget in (*views, plots[-1]):
        qtbot.addWidget(widget)
    for plot in plots:
        plot.setLabel("left", "Konum hatası (m)")  # an axis without a label is never scaled
        plot.plot([0.0, 0.5], [0.0, 2e-4])
        axis = plot.getPlotItem().getAxis("left")
        axis.setRange(0.0, 2e-4)
        assert axis.autoSIPrefixScale == 1.0 and "x0" not in axis.labelString()


def test_lro_record_fills_residuals_and_convergence(app, qtbot):
    page = opened(app, qtbot, DATA / "lro_f2p_s1/lro_f2p_s1_arc_solutions.csv")
    header = page.trust_header
    assert header.tiles[0].value.text() == "1.03" and header.tiles[0].unit.text() == "m"
    assert header.tiles[1].value.text() == "14" and header.tiles[1].pill.text() == "✓ Geçti"
    assert header.tiles[3].label.text() == "Referansa göre konum farkı"
    assert page.residuals_view.has_content and page.residuals_view.table.rowCount() == 16
    assert page.convergence_view.has_content and page.convergence_view.table.rowCount() == 14
    assert not page.consistency_view.has_content  # an arc solution holds no per-update NIS
    assert "commit 5cad9ff" in page.provenance.text() and "2 kanıt dosyası" in page.provenance.text()


def test_record_tools_only_on_record_tabs(app, qtbot):
    page = opened(app, qtbot, DATA / "tutorial_seed_41000_ukf_updates.csv")
    page.show()
    for widget, tools_visible in ((page.graph_page, True), (page.residuals_view, False),
                                  (page.convergence_view, False), (page.table, True), (page.products_view, False)):
        page.view_tabs.setCurrentWidget(widget)
        assert page.chart_tools.isVisible() is tools_visible
    buttons = page.products_view.buttons
    assert buttons["Görünümü CSV aktar…"].isEnabled()
    assert buttons["CCSDS OEM…"].isEnabled() is page.ccsds_button.isEnabled()
