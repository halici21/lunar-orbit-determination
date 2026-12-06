"""WP6.2: CCSDS OEM/OPM/OCM export from the Sonuçlar page (offscreen Qt, no physics).

A result bundle is written by the real ``write_console_bundle`` from recorded
solver output (no estimation), loaded by the real page, and exported through
the page's own method. Oracles: the arc-solution states and posterior
covariances that went into the bundle, the run's ``epoch_et_s`` (epoch =
``epoch_et_s + t_s``), and Orekit's OEM/OPM/OCM parsers when Orekit is
installed (skipped otherwise, as in the OEM/OPM/OCM writer tests).
"""
from __future__ import annotations

import json
import os
from types import SimpleNamespace

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PyQt5.QtWidgets import QApplication

from controllers.tracking_console_controller import TrackingConsoleController
from lunar_od import ccsds_ocm as ocm
from lunar_od import ccsds_odm as odm
from services.ccsds_export import CcsdsExportError, ccsds_export_problem, export_ccsds
from services.scenario_artifacts import write_console_bundle
from services.tracking_results import ResultLoadError, load_tracking_results
from tests.test_ccsds_odm_wp6_2 import _covariance, _orekit_et, _orekit_parser_builder
from tests.test_tracking_console import wait_until

ET0 = 8.123456789012345e8  # TDB s past J2000 of t_s = 0, a non-round binary value
STATES = np.array([[1.8371234567e6, -2.3e4, 1.1e5, -12.5, 1601.25, 3.75],
                   [1.7012345678e6, 4.1e5, -7.7e4, 210.5, 1540.0, -11.125]])


def _from_lower(cov):
    """The symmetric matrix the bundle carries: the lower triangle, mirrored."""
    low = np.tril(cov)
    return low + np.tril(cov, -1).T


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


def _bundle(tmp_path, *, epoch_et_s=ET0, cov=None):
    """Two BLS arc solutions; arc 2 has an augmented 7x7 posterior, arc 1 none."""
    folder = tmp_path / "run"
    folder.mkdir()
    (folder / "job.json").write_text("{}", encoding="utf-8")
    (folder / "effective_config.json").write_text("{}", encoding="utf-8")
    (folder / "fixture_force_model_manifest.json").write_text("{}", encoding="utf-8")
    cov7 = np.zeros((7, 7))
    cov7[:6, :6] = _covariance() if cov is None else cov
    cov7[6, 6] = 4.0  # a bias state: must not be exported
    solved = [SimpleNamespace(arc_id=k, estimated_state=STATES[k - 1], final_position_error_m=20. * k,
                              final_velocity_error_mps=.1, ukf_normalized_mean_nis=float("nan"),
                              operational_success=True, stop_reason="Converged",
                              observed_station_ids=(0,), posterior_covariance=c)
              for k, c in ((1, None), (2, cov7))]
    arcs = [SimpleNamespace(arc_id=1, t_pass_s=np.array([600., 900.]), obs_data=np.array([[600.]])),
            SimpleNamespace(arc_id=2, t_pass_s=np.array([7200.5, 7500.]), obs_data=np.array([[7300.]]))]
    path = write_console_bundle(
        SimpleNamespace(estimator_type="bls_lm", arc_results=solved), arcs, [0., 7500.],
        np.vstack([STATES[0], STATES[1]]), "2025-09-28 15:33:30",
        config=SimpleNamespace(name="fixture", output_dir=str(folder)), job_path=folder / "job.json",
        options={"measurement_seed": 1, "cold_start_seed": 2, "schedule_policy": "fixture"},
        project_root=tmp_path, epoch_et_s=epoch_et_s)
    return path


def test_bundle_records_epoch_and_six_by_six_covariance(tmp_path):
    path = _bundle(tmp_path)
    manifest = json.loads(path.with_name("fixture_result_manifest.json").read_text(encoding="utf-8"))
    assert manifest["epoch_et_s"] == ET0
    result = load_tracking_results(path)
    assert result.metadata["epoch_et_s"] == ET0
    first, second = result.updates
    assert first["covariance_lt"] is None
    cov = _covariance()
    # The bundle stores the posterior's lower triangle as repr(float): same doubles back.
    assert second["covariance_lt"] == tuple(cov[i, j] for i in range(6) for j in range(i + 1))
    assert ccsds_export_problem(result) is None


def test_partial_covariance_columns_are_rejected(tmp_path):
    path = _bundle(tmp_path)
    text = path.read_text(encoding="utf-8").splitlines()
    header = text[0].split(",")
    row = text[2].split(",")
    row[header.index("cov_vz_vz")] = ""
    path.write_text("\n".join([text[0], text[1], ",".join(row)]) + "\n", encoding="utf-8")
    with pytest.raises(ResultLoadError, match="kovaryans"):
        load_tracking_results(path)


def test_export_without_epoch_is_refused_with_reason(tmp_path):
    result = load_tracking_results(_bundle(tmp_path, epoch_et_s=None))
    assert "epoch_et_s" in ccsds_export_problem(result)
    with pytest.raises(CcsdsExportError, match="epoch_et_s"):
        export_ccsds(result, "oem", tmp_path / "x.oem")


def test_export_refuses_to_overwrite_a_source(tmp_path):
    path = _bundle(tmp_path)
    with pytest.raises(CcsdsExportError, match="Kaynak"):
        export_ccsds(load_tracking_results(path), "oem", path)


def test_page_exports_oem_opm_ocm_with_recorded_states(app, tmp_path):
    path = _bundle(tmp_path)
    console = TrackingConsoleController()
    console.show()
    try:
        assert not console.ccsds_button.isEnabled()
        console.open_result(path)
        wait_until(app, lambda: console.result is not None)
        assert console.ccsds_button.isEnabled()
        # Visible on the overview tab too, where the chart tools are hidden.
        console.show_overview()
        app.processEvents()
        assert console.ccsds_button.isVisible()
        assert set(console.ccsds_actions) == {"oem", "opm", "ocm"}
        out = tmp_path / "out"
        out.mkdir()
        oem_path = console.export_ccsds("oem", out / "fixture.oem")
        console.select_index(0)
        opm_path = console.export_ccsds("opm", out / "fixture.opm")
        ocm_path = console.export_ccsds("ocm", out / "fixture.ocm")
        assert "OCM kaydedildi" in console.status_label.text()
    finally:
        console.close()
        app.processEvents()

    epochs = ET0 + np.array([600., 7200.5])  # BLS solutions are at arc start
    cov = _from_lower(_covariance())
    oem = odm.read_oem(oem_path).segments[0]
    # km digits written with 17 significant digits: x1000 gives back the same m value
    # as the writer's own km round trip; exact equality is the contract.
    np.testing.assert_array_equal(oem.states_m, (STATES / 1e3) * 1e3)
    assert np.all(np.abs(oem.epochs_et_s - epochs) <= 0.5e-6 + 1e-9)  # 1 us epoch digits
    assert oem.interpolation is None and len(oem.covariances) == 1
    np.testing.assert_allclose(oem.covariances[0].covariance_m, cov, rtol=1e-15, atol=0)
    assert abs(oem.covariances[0].epoch_et_s - epochs[1]) <= 0.5e-6 + 1e-9
    opm = odm.read_opm(opm_path)
    np.testing.assert_array_equal(opm.state_m, (STATES[0] / 1e3) * 1e3)
    assert opm.covariance_m is None  # arc 1 recorded no covariance
    back = ocm.read_ocm(ocm_path)
    np.testing.assert_array_equal(back.segment.states_m, oem.states_m)
    np.testing.assert_allclose(back.segment.covariances[0].covariance_m, cov, rtol=1e-15, atol=0)
    assert "independent arc solution" in ocm_path.read_text(encoding="ascii")


def test_failed_export_reports_on_the_page(app, tmp_path):
    path = _bundle(tmp_path)
    console = TrackingConsoleController()
    try:
        console.open_result(path)
        wait_until(app, lambda: console.result is not None)
        assert console.export_ccsds("oem", path) is None
        assert "başarısız" in console.status_label.text()
    finally:
        console.close()
        app.processEvents()


def test_orekit_reads_desktop_exports_identically(tmp_path):
    builder, context = _orekit_parser_builder(tmp_path)
    from org.orekit.data import DataSource

    result = load_tracking_results(_bundle(tmp_path))
    files = {k: export_ccsds(result, k, tmp_path / f"d.{k}", selected_index=1) for k in ("oem", "opm", "ocm")}
    ours = odm.read_oem(files["oem"]).segments[0]
    lines = list(builder.buildOemParser().parseMessage(DataSource(str(files["oem"])))
                 .getSegments().get(0).getData().getEphemeridesDataLines())
    pos = np.array([[p.getPosition().getX(), p.getPosition().getY(), p.getPosition().getZ()] for p in lines])
    np.testing.assert_array_equal(pos, ours.states_m[:, :3])  # position difference exactly 0
    assert np.all(np.abs(np.array([_orekit_et(p.getDate(), context) for p in lines])
                         - ours.epochs_et_s) <= 1e-9)  # same text, both on TDB: round-off
    pv = (builder.buildOpmParser().parseMessage(DataSource(str(files["opm"])))
          .getData().getStateVectorBlock().toTimeStampedPVCoordinates())
    np.testing.assert_array_equal([pv.getPosition().getX(), pv.getPosition().getY(),
                                   pv.getPosition().getZ()], ours.states_m[1, :3])
    traj = (builder.buildOcmParser().parseMessage(DataSource(str(files["ocm"])))
            .getData().getTrajectoryBlocks().get(0))
    elements = np.array([[float(v) for v in s.getElements()] for s in traj.getTrajectoryStates()])
    np.testing.assert_array_equal(elements[:, :3], ours.states_m[:, :3])


def test_view_csv_export_keeps_source_covariance_columns(app, tmp_path):
    path = _bundle(tmp_path)
    console = TrackingConsoleController()
    try:
        console.open_result(path)
        wait_until(app, lambda: console.result is not None)
        dest = tmp_path / "view.csv"
        console.export_visible(dest)
    finally:
        console.close()
        app.processEvents()
    import csv
    with dest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert "covariance_lt" not in rows[0] and rows[0]["cov_x_x"] == ""
    assert float(rows[1]["cov_vz_vz"]) == _covariance()[5, 5]  # repr(float) round trip
