"""The Çözüm trust panel: what one recorded run says about whether it can be trusted.

Every number comes from the record (``services.tracking_results``) or its optional
evidence files (``services.trust_records``); a quantity the record does not hold is
``None`` and the panel shows "– Kayıt yok". The only statistic computed here is the
average NIS against its two-sided χ² interval, through
``lunar_od.diagnostics.analyze_average_consistency`` (Bar-Shalom, Li & Kirubarajan 2001,
§5.4; ``barshalom2001estimation``). Units: m, m/s, s.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from services.trust_records import Iteration, PassResidual, TrustRecords
from styles.tokens import Status
from widgets.readouts import Reading

__all__ = ["CONVERGED_STOPS", "LIMIT_STOPS", "NisConsistency", "TrustSummary", "nis_consistency",
           "position_sigma_3_m", "trust_summary"]

#: Stop reasons a batch solver records when its convergence test held.
CONVERGED_STOPS = frozenset({"Converged", "STATIONARY"})
#: Stop reasons that mean the solver stopped on a limit, not on its convergence test.
LIMIT_STOPS = frozenset({"MaxIter", "DampingLimit"})
_DIAGONAL = (0, 2, 5)  # xx, yy, zz in the row-major lower triangle of tracking_results.COVARIANCE_COLUMNS
_NIS_CONFIDENCE = 0.95


@dataclass(frozen=True)
class NisConsistency:
    """Average NIS of the accepted updates and its two-sided 95 % χ² interval."""
    count: int
    dimension: int
    mean: float
    lower: float
    upper: float
    excluded: int

    @property
    def inside(self) -> bool:
        return self.lower <= self.mean <= self.upper


@dataclass(frozen=True)
class TrustSummary:
    hero: Reading
    tiles: tuple[Reading, ...]
    nis: NisConsistency | None
    records: TrustRecords


def position_sigma_3_m(row: Mapping) -> float | None:
    """3σ position uncertainty, RSS of the recorded x, y, z variances (m); None without covariance."""
    terms = row.get("covariance_lt")
    if not terms:
        return None
    return 3.0 * math.sqrt(sum(terms[i] for i in _DIAGONAL))


def _nis_dimension(rows: Sequence[Mapping]) -> int | None:
    """Measurement dimension per update from the recorded NIS and normalized NIS (NIS / dimension)."""
    ratios = {round(r["nis"] / r["normalized_nis"], 6) for r in rows
              if r.get("nis") is not None and r.get("normalized_nis")}
    if len(ratios) != 1:
        return None
    ratio = ratios.pop()
    return int(ratio) if ratio >= 1 and ratio == int(ratio) else None


def nis_consistency(rows: Sequence[Mapping], metadata: Mapping) -> NisConsistency | None:
    """Average NIS of a per-update filter record; None when the record cannot support it."""
    if metadata.get("record_kind") != "ukf_update":
        return None  # an arc-solution row holds an arc-mean NIS, not one χ² statistic
    dimension = _nis_dimension(rows)
    used = [r for r in rows if r.get("nis") is not None]
    if dimension is None or not used:
        return None
    from lunar_od.diagnostics import analyze_average_consistency
    accepted = [r.get("accepted") is not False for r in used]
    try:
        result = analyze_average_consistency([r["nis"] for r in used], dimension,
                                             confidence=_NIS_CONFIDENCE, accepted=accepted)
    except ValueError:
        return None
    return NisConsistency(result.count, result.dimension, result.mean, result.lower, result.upper,
                          result.excluded)


def _hero(rows: Sequence[Mapping], metadata: Mapping) -> Reading:
    last = rows[-1] if rows else {}
    value = position_sigma_3_m(last)
    estimator = {"bls_lm": "BLS-LM", "srif": "SRIF", "ukf": "SR-UKF"}.get(metadata.get("estimator_type"), "")
    context = (f"{estimator} · T+{last['t_s'] / 3600:.2f} sa" if value is not None and estimator
               else "Bu kayıtta kovaryans yok" if value is None else f"T+{last['t_s'] / 3600:.2f} sa")
    return Reading("Son 3σ konum belirsizliği (RSS)", value, "m", 1, context)


def _residual_tile(passes: Sequence[PassResidual]) -> Reading:
    label = "Artık RMS"
    if not passes:
        return Reading(label, None, "", context="Artık kaydı yok")
    units = {p.unit for p in passes if p.measurement == passes[0].measurement}
    first = [p for p in passes if p.measurement == passes[0].measurement]
    total = sum(p.n for p in first)
    if all(p.sigma for p in first):
        # No verdict: the record holds no test for it. Under the noise model the value is near 1.
        value = math.sqrt(sum(p.n * (p.rms / p.sigma) ** 2 for p in first) / total)
        return Reading("Artık/σ RMS", value, "σ", 2,
                       f"{passes[0].measurement} · N={total} · gürültü modeline uyan kayıtta ≈ 1")
    value = math.sqrt(sum(p.n * p.rms ** 2 for p in first) / total)
    return Reading(label, value, units.pop(), 2,
                   f"{passes[0].measurement} · N={total} · σ kayıtlı değil, artık/σ hesaplanmaz")


def _convergence_tile(rows: Sequence[Mapping], metadata: Mapping, history: Sequence[Iteration]) -> Reading:
    label = "Yakınsama"
    stop = rows[-1].get("stop_reason") if rows and metadata.get("record_kind") == "arc_solution" else None
    if history:
        status = (Status.PASS if stop in CONVERGED_STOPS else Status.WARN if stop in LIMIT_STOPS
                  else Status.UNKNOWN)
        return Reading(label, float(len(history)), "yineleme", 0, f"duruş: {stop or 'kayıt yok'}", status,
                       "Yakınsama testiyle durdu → Geçti; yineleme/sönüm sınırıyla durdu → Uyarı.")
    if metadata.get("record_kind") == "ukf_update" and rows:
        accepted = sum(r.get("accepted") is True for r in rows)
        return Reading(label, float(len(rows)), "güncelleme", 0, f"{accepted} kabul · sıralı süzgeç")
    if stop:
        return Reading(label, None, "", context=f"duruş: {stop} · yineleme geçmişi kayıtlı değil")
    return Reading(label, None, "", context="Yakınsama kaydı yok")


def _nis_tile(nis: NisConsistency | None) -> Reading:
    if nis is None:
        return Reading("NIS tutarlılığı", None, "", context="Güncelleme başına NIS kaydı yok")
    return Reading("Ortalama NIS", nis.mean, "boyutsuz", 2,
                   f"%95 aralık {nis.lower:.2f}–{nis.upper:.2f} · N={nis.count} · m={nis.dimension}",
                   Status.PASS if nis.inside else Status.WARN,
                   "Ortalama NIS iki yanlı χ² aralığında → Geçti. Tek koşu boyunca güncellemeler "
                   "beyaz değilse aralık iyimserdir.")


def _error_tile(rows: Sequence[Mapping], metadata: Mapping) -> Reading:
    role = metadata.get("state_role")
    label = "Referansa göre konum farkı" if role and role != "truth" else "Gerçeğe göre konum hatası"
    if not rows:
        return Reading(label, None, "", context="Kayıt yok")
    last = rows[-1]
    return Reading(label, last["position_error_m"], "m", 1, f"son kayıt · T+{last['t_s'] / 3600:.2f} sa")


def trust_summary(rows: Sequence[Mapping], metadata: Mapping, records: TrustRecords) -> TrustSummary:
    """Header readings of the trust panel for one loaded run."""
    nis = nis_consistency(rows, metadata)
    tiles = (_residual_tile(records.passes), _convergence_tile(rows, metadata, records.convergence),
             _nis_tile(nis), _error_tile(rows, metadata))
    return TrustSummary(_hero(rows, metadata), tiles, nis, records)
