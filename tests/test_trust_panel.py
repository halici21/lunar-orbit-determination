"""Çözüm trust panel: the evidence files, the header readings and the LRO record export."""
import json
import math
from pathlib import Path

import pytest

from services.run_details import load_run_with_details
from services.trust_panel import nis_consistency, position_sigma_3_m, trust_summary
from services.trust_records import TrustRecords, load_trust_records
from services.tracking_results import ResultLoadError
from styles.tokens import Status

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/media/desktop/data"
TUTORIAL = DATA / "tutorial_seed_41000_ukf_updates.csv"
LRO = DATA / "lro_f2p_s1/lro_f2p_s1_arc_solutions.csv"
LRO_STUDY = ROOT / "studies/phase17/results/phase_f2p_lro_three_day_arc_edited.json"


def readings(path):
    result, details = load_run_with_details(path)
    summary = trust_summary(result.updates, result.metadata, details["trust_records"])
    return result, summary, {r.label: r for r in (summary.hero, *summary.tiles)}


def test_tutorial_record_states_what_it_holds_and_what_it_does_not():
    _, summary, by_label = readings(TUTORIAL)
    assert by_label["Son 3σ konum belirsizliği (RSS)"].value is None  # UKF updates carry no covariance
    assert by_label["Artık RMS"].value is None and by_label["Artık RMS"].context == "Artık kaydı yok"
    assert by_label["Yakınsama"].value == 124 and by_label["Yakınsama"].unit == "güncelleme"
    nis = summary.nis
    assert (nis.count, nis.dimension, nis.excluded) == (124, 3, 0)
    assert nis.lower < nis.mean < nis.upper and by_label["Ortalama NIS"].status is Status.PASS
    assert by_label["Gerçeğe göre konum hatası"].value == pytest.approx(25.19340834501516, rel=1e-15, abs=0.0)  # float64 copy


def test_lro_record_reproduces_the_study_numbers():
    study = json.loads(LRO_STUDY.read_text(encoding="utf-8"))["runs"]["S1"]
    _, summary, by_label = readings(LRO)
    # Independent check: the pass-weighted RMS of the per-pass range residuals equals the
    # study's own post-fit RMS (same residual set, float64 sums over 6989 points).
    assert by_label["Artık RMS"].value == pytest.approx(study["postfit_rms_m"], rel=1e-12)
    assert by_label["Yakınsama"].value == study["iterations"] == len(summary.records.convergence)
    assert by_label["Yakınsama"].status is Status.PASS  # recorded stop: STATIONARY
    assert by_label["Referansa göre konum farkı"].value == pytest.approx(
        math.dist(study["x0_minus_reference"][:3], (0, 0, 0)), rel=1e-15, abs=0.0)  # float64 norm
    assert summary.nis is None and by_label["NIS tutarlılığı"].value is None
    assert by_label["Son 3σ konum belirsizliği (RSS)"].value is None  # the study saved no state covariance
    assert [p.station_id for p in summary.records.passes].count("103") >= 1
    assert sum(p.n for p in summary.records.passes) == sum(p["n"] for p in study["per_pass"])


@pytest.mark.parametrize("stop, status", [("Converged", Status.PASS), ("STATIONARY", Status.PASS),
                                          ("MaxIter", Status.WARN), ("DampingLimit", Status.WARN),
                                          ("Other", Status.UNKNOWN)])
def test_convergence_status_comes_from_the_recorded_stop_reason(tmp_path, stop, status):
    (tmp_path / "r_convergence.csv").write_text("iteration,cost,rms_m\n1,10,2\n2,5,1\n", encoding="utf-8")
    records = load_trust_records(tmp_path / "r_arc_solutions.csv", "r")
    rows = [{"t_s": 0.0, "position_error_m": 1.0, "stop_reason": stop}]
    summary = trust_summary(rows, {"record_kind": "arc_solution"}, records)
    assert summary.tiles[1].status is status and summary.tiles[1].value == 2


def test_hero_is_three_sigma_rss_of_the_recorded_position_variances():
    terms = [0.0] * 21
    terms[0], terms[2], terms[5] = 4.0, 9.0, 12.0  # σx² = 4, σy² = 9, σz² = 12 m²
    assert position_sigma_3_m({"covariance_lt": tuple(terms)}) == pytest.approx(15.0, rel=1e-15)  # 3·√25
    assert position_sigma_3_m({"covariance_lt": None}) is None


def test_residual_sigma_tile_uses_recorded_sigma(tmp_path):
    (tmp_path / "r_pass_residuals.csv").write_text(
        "pass_id,station_id,measurement,n,mean,rms,unit,sigma\n1,A,range,3,0,2,m,2\n2,B,range,1,0,4,m,2\n",
        encoding="utf-8")
    records = load_trust_records(tmp_path / "r_arc_solutions.csv", "r")
    tile = trust_summary([], {}, records).tiles[0]
    # √((3·1² + 1·2²)/4) = √(7/4)
    assert tile.label == "Artık/σ RMS" and tile.value == pytest.approx(math.sqrt(7 / 4), rel=1e-15)


def test_nis_needs_a_per_update_record_with_one_dimension():
    rows = [{"nis": 3.0, "normalized_nis": 1.0, "accepted": True}, {"nis": 4.0, "normalized_nis": 2.0}]
    assert nis_consistency(rows, {"record_kind": "ukf_update"}) is None  # dimensions 3 and 2 disagree
    assert nis_consistency(rows[:1], {"record_kind": "arc_solution"}) is None
    rejected = [{"nis": 3.0, "normalized_nis": 1.0, "accepted": False}]
    assert nis_consistency(rejected, {"record_kind": "ukf_update"}) is None  # nothing accepted


@pytest.mark.parametrize("name, text, message", [
    ("r_convergence.csv", "iteration,cost,rms_m\n2,1,1\n", "1'den başlayıp"),
    ("r_convergence.csv", "iteration,cost,rms_m\n1,-1,1\n", "cost geçersiz"),
    ("r_convergence.csv", "iteration,cost\n1,1\n", "eksik sütun rms_m"),
    ("r_convergence.csv", "iteration,cost,rms_m\n", "yineleme kaydı yok"),
    ("r_pass_residuals.csv", "pass_id,station_id,measurement,n,mean,rms,unit\n1,A,range,0,0,1,m\n", "n ≥ 1"),
    ("r_pass_residuals.csv", "pass_id,station_id,measurement,n,mean,rms,unit\n1,A,range,1,0,1,m\n1,A,range,1,0,1,m\n",
     "yinelenen"),
    ("r_pass_residuals.csv", "pass_id,station_id,measurement,n,mean,rms,unit,sigma\n1,A,range,1,0,1,m,0\n",
     "sigma must be positive"),
])
def test_malformed_evidence_files_are_refused(tmp_path, name, text, message):
    (tmp_path / name).write_text(text, encoding="utf-8")
    with pytest.raises(ResultLoadError, match=message):
        load_trust_records(tmp_path / "r_arc_solutions.csv", "r")


def test_missing_evidence_files_mean_no_record(tmp_path):
    assert load_trust_records(tmp_path / "r_arc_solutions.csv", "r") == TrustRecords((), (), ())


def test_exporter_copies_the_study_without_computing(tmp_path):
    from tools.export_lro_console_record import export
    path = export(LRO_STUDY, "S1", tmp_path, "lro_f2p_s1")
    committed = LRO.parent
    for suffix in ("_arc_solutions.csv", "_convergence.csv", "_pass_residuals.csv", "_predeclaration.json"):
        name = f"lro_f2p_s1{suffix}"
        assert (tmp_path / name).read_bytes() == (committed / name).read_bytes(), suffix
    fresh, kept = (json.loads((folder / "lro_f2p_s1_result_manifest.json").read_text(encoding="utf-8"))
                   for folder in (tmp_path, committed))
    # The commit comes from git history, which a shallow CI clone may not hold.
    assert {**fresh, "commit": None} == {**kept, "commit": None}
    assert kept["epoch"] is None and "state covariance" in kept["not_recorded"]
    assert path.name == "lro_f2p_s1_arc_solutions.csv"
