"""Export a loaded arc-solution result as CCSDS OEM, OPM or OCM (KVN, 502.0-B-3; WP6.2).

Only serializes what the run recorded; never propagates or estimates. Each arc
solution is an independent estimate at its own epoch (arc start for BLS-LM and
SRIF, last observation for the UKF), so the OEM/OCM carry no interpolation
keywords and say so in a COMMENT. Epochs are ``epoch_et_s + t_s``, where
``epoch_et_s`` is the SPICE ET (TDB s past J2000) of ``t_s = 0`` recorded in
the result manifest by the run itself. Covariances, when the run recorded them,
are the leading 6x6 position/velocity block in m, m/s units.
"""
from __future__ import annotations

from pathlib import Path

__all__ = ["CCSDS_KINDS", "CcsdsExportError", "ccsds_export_problem", "export_ccsds"]

#: Message kind -> (file suffix, Turkish menu label).
CCSDS_KINDS = {
    "oem": (".oem", "OEM: tüm yay çözümleri"),
    "opm": (".opm", "OPM: seçili yay çözümü"),
    "ocm": (".ocm", "OCM: tüm yay çözümleri"),
}
_STATE_KEYS = ("x_m", "y_m", "z_m", "vx_mps", "vy_mps", "vz_mps")


class CcsdsExportError(ValueError):
    """The loaded result cannot be written as a CCSDS message."""


def ccsds_export_problem(result) -> str | None:
    """Return why ``result`` cannot be exported (Turkish), or ``None`` when it can."""
    if result is None:
        return "Önce bir sonuç açın."
    meta = result.metadata
    if meta.get("record_kind") != "arc_solution":
        return "CCSDS dışa aktarma yalnız yay çözümü sonuçlarında var (tahmin edilen durum gerekir)."
    if not isinstance(meta.get("epoch_et_s"), float):
        return "Manifestte epoch_et_s (t=0 anının SPICE ET değeri) yok; bu koşu eski sürümle üretilmiş."
    if meta.get("origin") != "Moon" or meta.get("frame") != "J2000":
        return "CCSDS dışa aktarma Ay merkezli J2000 durumları gerektirir."
    times = [row["t_s"] for row in result.updates]
    if any(b <= a for a, b in zip(times, times[1:])):
        return "Yay çözüm epokları kesin artan değil; OEM/OCM yazılamaz."
    return None


def _comments(result) -> list[str]:
    meta = result.metadata
    source = result.sources[0]
    return [
        f"Source: {Path(source['path']).name} sha256 {source['sha256']}.",
        f"Estimator: {meta.get('estimator_type', 'unknown')}; commit {meta.get('commit') or 'unknown'}.",
        "Each state is an independent arc solution at its own epoch; do not interpolate.",
    ]


def _covariance(row):
    import numpy as np

    terms = row.get("covariance_lt")
    if terms is None:
        return None
    cov = np.zeros((6, 6))
    k = 0
    for i in range(6):
        for j in range(i + 1):
            cov[i, j] = cov[j, i] = terms[k]
            k += 1
    return cov


def _segment(result, object_name: str, object_id: str):
    import numpy as np
    from lunar_od.ccsds_odm import OemCovariance, OemSegment

    et0 = result.metadata["epoch_et_s"]
    rows = result.updates
    epochs = np.array([et0 + row["t_s"] for row in rows])
    states = np.array([[row[k] for k in _STATE_KEYS] for row in rows])
    covs = tuple(OemCovariance(float(e), c) for e, c in
                 ((e, _covariance(r)) for e, r in zip(epochs, rows)) if c is not None)
    return OemSegment(epochs, states, object_name, object_id, covariances=covs,
                      comments=tuple(_comments(result)))


def export_ccsds(result, kind: str, path, *, selected_index: int | None = None,
                 object_name: str = "LUNAR_OD", object_id: str | None = None,
                 originator: str = "LUNAR_OD", creation_date: str | None = None) -> Path:
    """Write ``result`` as ``kind`` ("oem", "opm" or "ocm") to ``path`` and return it.

    The OPM holds the row ``selected_index`` (default: the last arc solution).
    Refuses to overwrite any of the result's own source files.
    """
    from lunar_od.ccsds_odm import OdmFormatError, write_oem, write_opm
    from lunar_od.ccsds_ocm import write_ocm

    if kind not in CCSDS_KINDS:
        raise CcsdsExportError(f"Bilinmeyen CCSDS türü: {kind!r}")
    problem = ccsds_export_problem(result)
    if problem:
        raise CcsdsExportError(problem)
    out = Path(path).resolve()
    if any(out == Path(s["path"]).resolve() for s in result.sources):
        raise CcsdsExportError("Kaynak arşiv dosyasının üzerine dışa aktarılamaz.")
    object_id = object_id or result.name
    common = dict(originator=originator, creation_date=creation_date)
    try:
        seg = _segment(result, object_name, object_id)
        if kind == "oem":
            return write_oem(out, seg, **common)
        if kind == "ocm":
            return write_ocm(out, seg, **common)
        index = len(result.updates) - 1 if selected_index is None else int(selected_index)
        if not 0 <= index < len(result.updates):
            raise CcsdsExportError("Seçili yay çözümü yok.")
        cov = _covariance(result.updates[index])
        return write_opm(out, float(seg.epochs_et_s[index]), seg.states_m[index],
                         object_name=object_name, object_id=object_id, covariance_m=cov,
                         header_comments=_comments(result), **common)
    except OdmFormatError as exc:
        raise CcsdsExportError(f"CCSDS yazılamadı: {exc}") from exc

