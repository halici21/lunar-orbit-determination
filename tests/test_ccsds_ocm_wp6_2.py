"""WP6.2 / REQ-IO-002: CCSDS 502.0-B-3 KVN OCM writer with covariance.

Oracles:
* Round trip through the module's own minimal reader: the kilometre values read
  back are bit-identical to ``state_m / 1000`` (17 significant digits written).
* The standard's required keywords and block structure (502.0-B-3 Section 6,
  Tables 6-3, 6-4, 6-6), checked against the written text.
* The covariance lower triangle (LTM) order, checked against independently
  indexed values.
* Orekit's OCM parser, only when Orekit (``orekit_jpype``) and a JVM are
  installed; otherwise skipped with the reason (same pattern as the OEM/OPM tests).
"""

from __future__ import annotations

import numpy as np
import pytest

from lunar_od import ccsds_ocm as ocm
from lunar_od import ccsds_odm as odm
from tests.test_ccsds_odm_wp6_2 import (CREATED, ET0, _covariance, _orekit_et,
                                  _orekit_parser_builder, _trajectory)


def _segment(**kwargs):
    epochs, states = _trajectory()
    cov = _covariance()
    seg = odm.OemSegment(
        epochs, states, "LUNAR SAT", "2026-999A",
        covariances=(odm.OemCovariance(epochs[0], cov), odm.OemCovariance(epochs[3], 2 * cov)),
        **kwargs)
    return seg, epochs, states, cov


def _ocm_text(**kwargs):
    seg, epochs, states, cov = _segment()
    return ocm.format_ocm(seg, originator="LUNAR_OD", creation_date=CREATED, **kwargs), epochs, states, cov


def _keys(text: str) -> dict[str, str]:
    out = {}
    for line in text.splitlines():
        if "=" in line and not line.startswith("COMMENT"):
            key, _, value = line.partition("=")
            out.setdefault(key.strip(), value.strip())
    return out


def test_ocm_round_trip_states_bit_exact_in_km():
    text, epochs, states, cov = _ocm_text()
    back = ocm.read_ocm(text)
    seg = back.segment
    # 17 significant digits: the kilometre double read back is the one written.
    np.testing.assert_array_equal(back.states_km, states / 1.0e3)
    np.testing.assert_array_equal(seg.states_m, (states / 1.0e3) * 1.0e3)
    # Epochs are written to 1 us (decimals=6): half a unit plus float64 round-off.
    assert np.all(np.abs(seg.epochs_et_s - epochs) <= 0.5e-6 + 1e-9)
    assert back.epoch_tzero_et_s == seg.epochs_et_s[0]
    assert (back.traj_basis, back.cov_basis) == ("DETERMINED", "DETERMINED")
    assert (seg.center_name, seg.ref_frame) == ("MOON", "EME2000")
    assert (seg.object_name, seg.object_id) == ("LUNAR SAT", "2026-999A")


def test_ocm_round_trip_covariance():
    text, epochs, _, cov = _ocm_text()
    covs = ocm.read_ocm(text).segment.covariances
    assert len(covs) == 2
    # km**2 digits written with 17 significant digits, x1e6 on read: 1 ulp-level.
    np.testing.assert_allclose(covs[0].covariance_m, cov, rtol=1e-15, atol=0)
    np.testing.assert_allclose(covs[1].covariance_m, 2 * cov, rtol=1e-15, atol=0)
    assert abs(covs[1].epoch_et_s - epochs[3]) <= 0.5e-6 + 1e-9
    assert covs[0].cov_ref_frame == "EME2000"


def test_ocm_required_keywords_and_block_order():
    text, *_ = _ocm_text()
    lines = text.splitlines()
    assert lines[0] == "CCSDS_OCM_VERS = 3.0"
    keys = _keys(text)
    # Header (Table 6-2) and metadata (Table 6-3): EPOCH_TZERO is mandatory.
    for key in ("CREATION_DATE", "ORIGINATOR", "TIME_SYSTEM", "EPOCH_TZERO"):
        assert key in keys
    assert keys["TIME_SYSTEM"] == "TDB"
    # Trajectory (Table 6-4) and covariance (Table 6-6) blocks.
    assert keys["CENTER_NAME"] == "MOON" and keys["TRAJ_REF_FRAME"] == "EME2000"
    assert keys["TRAJ_TYPE"] == "CARTPV" and keys["TRAJ_BASIS"] == "DETERMINED"
    assert keys["COV_TYPE"] == "CARTPV" and keys["COV_ORDERING"] == "LTM"
    assert keys["COV_REF_FRAME"] == "EME2000"
    assert "MCI" not in keys.values()  # SANA MCI is Mars-centred
    order = [lines.index(tag) for tag in ("META_START", "META_STOP", "TRAJ_START", "TRAJ_STOP",
                                          "COV_START", "COV_STOP")]
    assert order == sorted(order)


def test_ocm_covariance_line_is_lower_triangle_in_km2():
    text, _, _, cov = _ocm_text()
    lines = text.splitlines()
    first = lines[lines.index("COV_ORDERING = LTM") + 1].split()
    assert len(first) == 22
    values = [float(v) for v in first[1:]]
    # The writer symmetrizes first (0.5 (P + P^T)), then divides by 1e6 and
    # prints 17 significant digits: the same double is read back.
    sym = 0.5 * (cov + cov.T)
    expected = [sym[i, j] / 1.0e6 for i in range(6) for j in range(i + 1)]
    assert values == expected
    # Spot-check the order by index: term 7 is C(X_DOT, X), the last is C(Z_DOT, Z_DOT).
    assert values[6] == sym[3, 0] / 1.0e6 and values[20] == sym[5, 5] / 1.0e6


def test_ocm_without_covariance_and_options():
    seg, epochs, *_ = _segment(interpolation="HERMITE", interpolation_degree=5)
    seg = odm.OemSegment(seg.epochs_et_s, seg.states_m, seg.object_name, seg.object_id,
                         interpolation="HERMITE", interpolation_degree=5)
    text = ocm.format_ocm(seg, originator="O", creation_date=CREATED, message_id="M-1",
                          epoch_tzero_et_s=ET0 - 60.0, traj_basis="simulated")
    assert "COV_START" not in text and "MESSAGE_ID = M-1" in text
    back = ocm.read_ocm(text)
    assert back.cov_basis is None and back.traj_basis == "SIMULATED"
    assert back.segment.interpolation == "HERMITE" and back.segment.interpolation_degree == 5
    assert abs(back.epoch_tzero_et_s - (ET0 - 60.0)) <= 0.5e-6 + 1e-9


def test_ocm_output_is_deterministic_ascii_and_file_round_trip(tmp_path):
    text, *_ = _ocm_text()
    assert text == _ocm_text()[0]
    text.encode("ascii")
    seg, *_ = _segment()
    path = ocm.write_ocm(tmp_path / "x.ocm", seg, originator="LUNAR_OD", creation_date=CREATED)
    assert path.read_bytes() == text.encode("ascii")
    np.testing.assert_array_equal(ocm.read_ocm(path).states_km, ocm.read_ocm(text).states_km)


@pytest.mark.parametrize("kwargs, match", [
    (dict(traj_basis="GUESSED"), "TRAJ_BASIS"),
    (dict(cov_basis=""), "COV_BASIS"),
    (dict(originator=""), "ORIGINATOR"),
])
def test_ocm_invalid_options_rejected(kwargs, match):
    seg, *_ = _segment()
    args = dict(originator="O", creation_date=CREATED) | kwargs
    with pytest.raises(odm.OdmFormatError, match=match):
        ocm.format_ocm(seg, **args)


def test_ocm_invalid_segment_rejected():
    seg, epochs, states, cov = _segment()
    bad_frame = odm.OemSegment(epochs, states, "S", "I", ref_frame="MCI")
    with pytest.raises(odm.OdmFormatError, match="Mars"):
        ocm.format_ocm(bad_frame, originator="O")
    mixed = odm.OemSegment(epochs, states, "S", "I", covariances=(
        odm.OemCovariance(epochs[0], cov, "EME2000"), odm.OemCovariance(epochs[1], cov, "ICRF")))
    with pytest.raises(odm.OdmFormatError, match="single COV_REF_FRAME"):
        ocm.format_ocm(mixed, originator="O")


@pytest.mark.parametrize("edit, match", [
    (lambda t: t.replace("CCSDS_OCM_VERS = 3.0", "CCSDS_OCM_VERS = 2.0"), "version must be 3.0"),
    (lambda t: t.replace("TIME_SYSTEM = TDB", "TIME_SYSTEM = UTC"), "TIME_SYSTEM"),
    (lambda t: t.replace("TRAJ_TYPE = CARTPV", "TRAJ_TYPE = KEPLERIAN"), "TRAJ_TYPE"),
    (lambda t: t.replace("COV_ORDERING = LTM", "COV_ORDERING = UTM"), "COV_ORDERING"),
    (lambda t: t.replace("TRAJ_STOP\n", ""), "TRAJ_START without TRAJ_STOP"),
    (lambda t: t.replace("EPOCH_TZERO", "EPOCH_TZER0"), "EPOCH_TZERO"),
    (lambda t: t + "TRAJ_START\nTRAJ_STOP\n", "unexpected"),
])
def test_ocm_reader_rejects_malformed_files(edit, match):
    text, *_ = _ocm_text()
    with pytest.raises(odm.OdmFormatError, match=match):
        ocm.read_ocm(edit(text))


# ---------------------------------------------------------------------------
# Orekit cross-read (optional: runs only where orekit_jpype and a JVM exist)
# ---------------------------------------------------------------------------

def test_orekit_reads_ocm_positions_identically(tmp_path):
    builder, context = _orekit_parser_builder(tmp_path)
    from org.orekit.data import DataSource

    text, epochs, states, cov = _ocm_text()
    path = tmp_path / "orekit.ocm"
    path.write_text(text, encoding="ascii")
    message = builder.buildOcmParser().parseMessage(DataSource(str(path)))
    assert str(message.getMetadata().getTimeSystem()) == "TDB"
    traj = message.getData().getTrajectoryBlocks().get(0)
    assert str(traj.getMetadata().getCenter().getName()).upper() == "MOON"
    assert str(traj.getMetadata().getTrajReferenceFrame().getName()) == "EME2000"
    rows = list(traj.getTrajectoryStates())
    orekit_states = np.array([[float(v) for v in s.getElements()] for s in rows])
    ours = ocm.read_ocm(text).segment
    # Same km digits, same x1000 scaling: position and velocity difference exactly 0.
    np.testing.assert_array_equal(orekit_states[:, :3], ours.states_m[:, :3])
    np.testing.assert_array_equal(orekit_states[:, 3:], ours.states_m[:, 3:])
    et = np.array([_orekit_et(s.getDate(), context) for s in rows])
    assert np.all(np.abs(et - epochs) <= 0.5e-6 + 1e-9)
    covs = list(message.getData().getCovarianceBlocks().get(0).getCovariances())
    assert len(covs) == 2
    m = covs[0].getMatrix()
    orekit_cov = np.array([[m.getEntry(i, j) for j in range(6)] for i in range(6)])
    # Orekit and this reader scale the same km**2 digits by 1e6: round-off only.
    np.testing.assert_allclose(orekit_cov, cov, rtol=1e-15, atol=0)
    assert abs(_orekit_et(covs[1].getDate(), context) - epochs[3]) <= 0.5e-6 + 1e-9
