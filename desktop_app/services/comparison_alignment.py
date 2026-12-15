"""Alignment checklist of two recorded runs (desktop design brief §9.4).

A difference between two runs says something about one variable only when everything
else is the same. Each row answers one such question from the records alone:

* ``PASS``: both runs recorded the evidence and it is equal;
* ``WARN``: it differs, the declared variable differs and belongs to this row, and no other
  recorded setting that can produce the difference has changed;
* ``FAIL``: it differs and the declared variable does not explain it;
* ``UNKNOWN``: at least one run did not record the evidence. A known difference wins
  over missing evidence, and missing evidence is never shown as a pass.

What no row judges is not silent: ``uncovered`` names the other changed settings and
``remarks`` says when the code, the packages or the working tree differ. Nothing is
propagated or re-estimated.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from services.comparison_evidence import JUDGED_FIELDS, ROW_EVIDENCE, ComparedRun, Evidence, declared_value
from styles.tokens import Status

__all__ = ["Alignment", "AlignmentRow", "VARIABLE_LABELS", "build_alignment"]

#: Variables the comparison page can declare, with their labels.
VARIABLE_LABELS: dict[str, str] = {
    "none": "Genel / değişken belirtilmedi", "estimator_type": "Çözücü", "start_mode": "Başlangıç modu",
    "noise": "Gürültü", "measurement_seed": "Gürültü seed'i", "network": "İstasyon ağı",
    "measurement_type": "Ölçüm türü", "max_iter": "İterasyon sınırı", "sample_step_s": "Örnekleme adımı",
    "ukf_alpha": "UKF α", "rtol": "İntegrasyon rtol",
}
#: Rows a declared variable changes by itself. Other variables (estimator, iteration limit,
#: UKF α) must leave all six rows equal.
_CONTROLLED_ROWS: dict[str, frozenset[str]] = {
    "start_mode": frozenset({"initial_error", "initial_covariance"}),
    "noise": frozenset({"noise_seed"}),
    "measurement_seed": frozenset({"noise_seed"}),
    "network": frozenset({"visibility", "measurements"}),
    "measurement_type": frozenset({"measurements"}),
    "sample_step_s": frozenset({"measurements", "visibility"}),
    "rtol": frozenset({"truth"}),
}
_ROWS = (
    ("truth", "Gerçek yörünge",
     "Kayıtlı gerçek ya da referans durumlar, ortak epokların hepsinde birebir eşit olmalı."),
    ("measurements", "Ölçüm modeli ve takvimi",
     "Ölçüm ayarları, ölçüm epokları ve SPICE kernel'leri eşit olmalı. Ölçüm değerleri kaydedilmez: "
     "ölçümler ancak yörünge, görünürlük, gürültü ve kod da eşitse aynıdır."),
    ("visibility", "Görünürlük",
     "İstasyonlar, görünürlük ayarları ve kayıtlı ölçüm aralıkları eşit olmalı."),
    ("noise_seed", "Gürültü seed'i",
     "İki koşu aynı ölçüm gürültüsü seed'ini kullanmalı ya da gürültü ikisinde de kapalı olmalı."),
    ("initial_error", "Başlangıç hatası",
     "Başlangıç hatası soğuk başlangıç seed'inden, yay sırasına göre çekilir; seed, başlangıç modu ve "
     "ortak yayların sırası eşit olmalı."),
    ("initial_covariance", "Başlangıç kovaryansı",
     "Kayıtlı başlangıç kovaryansları eşit olmalı. Masaüstü koşuları bu değeri kaydetmez."),
)


@dataclass(frozen=True)
class AlignmentRow:
    """One checklist row: what must match, the verdict, its evidence and its rule."""
    key: str
    label: str
    status: Status
    detail: str
    rule: str


@dataclass(frozen=True)
class Alignment:
    """The six rows, the changed settings no row judged, and remarks on code and packages."""
    rows: tuple[AlignmentRow, ...]
    uncovered: tuple[str, ...]
    remarks: tuple[str, ...]

    @property
    def summary(self) -> str:
        """One line: how many rows hold, which do not, and how many other settings changed."""
        counts = {status: sum(row.status is status for row in self.rows) for status in Status}
        parts = [f"{counts[Status.PASS]}/{len(self.rows)} aynı"]
        for status, text in ((Status.WARN, "incelenen değişken"), (Status.FAIL, "bildirilmemiş fark"),
                             (Status.UNKNOWN, "kayıt yok")):
            if counts[status]:
                parts.append(f"{counts[status]} {text}")
        if self.uncovered:
            parts.append(f"listede olmayan {len(self.uncovered)} ayar farkı")
        return "Hizalama · " + " · ".join(parts)


def _shortened(parts: Sequence[str]) -> str:
    return parts[0] + (f" (+{len(parts) - 1})" if len(parts) > 1 else "")


def _verdict(evidence: Evidence, declared: bool, variable: str) -> tuple[Status, str, tuple[str, ...]]:
    """Status, detail and tooltip lines of one row: differences first, then missing, then equal."""
    causes = evidence.causes if evidence.effects else {}
    differences = (*evidence.settings.values(), *evidence.effects, *causes.values())
    if differences:
        others = [text for name, text in {**evidence.settings, **causes}.items() if name != variable]
        if declared and not others:
            return (Status.WARN, f"incelenen değişken · {_shortened(differences)}",
                    ("Fark, seçilen değişkenin kendisi ya da sonucu.", *differences))
        undeclared = [text for name, text in evidence.settings.items() if name != variable]
        shown = [*undeclared, *evidence.effects, *(text for name, text in causes.items() if name != variable)]
        return (Status.FAIL, _shortened(shown or differences),
                ("Fark var ve incelenen değişken bunu açıklamıyor.", *differences))
    if evidence.missing:
        return (Status.UNKNOWN, f"kayıtta yok: {_shortened(evidence.missing)}",
                ("Koşulardan en az biri kaydetmedi: " + ", ".join(evidence.missing),))
    return Status.PASS, evidence.equal, ()


def _changed_variable(a: ComparedRun, b: ComparedRun, variable: str) -> str:
    """The declared variable when both runs recorded it with different values, else ``"none"``."""
    values = declared_value(a, variable), declared_value(b, variable)
    return variable if None not in values and values[0] != values[1] else "none"


def _uncovered(differences: Sequence[Mapping[str, Any]], judged: set[str]) -> tuple[str, ...]:
    """Changed settings and force contracts, as ``group.name``, that no row and no declaration names."""
    found: dict[str, None] = {}
    for difference in differences:
        group, *leaf = difference["field"].split(".")[:2]
        if group in {"config", "options", "force"} and not set(leaf) & judged:
            found[".".join((group, *leaf))] = None
    return tuple(found)


def _remarks(a: ComparedRun, b: ComparedRun) -> tuple[str, ...]:
    """Code and package differences: equal settings need equal code to mean an equal run."""
    remarks = []
    commits = [None if run.metadata.get("commit") == "Bilinmiyor" else run.metadata.get("commit") for run in (a, b)]
    if None in commits:
        remarks.append("kod sürümü kayıtta yok")
    elif commits[0] != commits[1] or a.metadata.get("code_hashes") != b.metadata.get("code_hashes"):
        remarks.append("kod sürümleri farklı")
    dirty = [side for side, run in (("A", a), ("B", b)) if run.metadata.get("working_tree_dirty") is True]
    if dirty:
        remarks.append(f"commit edilmemiş kodla koşuldu: {', '.join(dirty)}")
    if a.environment and b.environment and a.environment.packages != b.environment.packages:
        remarks.append("paket sürümleri farklı")
    return tuple(remarks)


def build_alignment(a: ComparedRun, b: ComparedRun, differences: Sequence[Mapping[str, Any]],
                    variable: str) -> Alignment:
    """The checklist of A and B with the declared ``variable``; ``differences`` as in the settings tab."""
    changed = _changed_variable(a, b, variable)
    controlled = _CONTROLLED_ROWS.get(changed, frozenset())
    rows, judged = [], {*JUDGED_FIELDS, changed}
    for key, label, rule in _ROWS:
        evidence = ROW_EVIDENCE[key](a, b)
        judged.update(evidence.settings, evidence.causes if evidence.effects else ())
        status, detail, lines = _verdict(evidence, key in controlled, changed)
        rows.append(AlignmentRow(key, label, status, detail, "\n".join((rule, *lines))))
    return Alignment(tuple(rows), _uncovered(differences, judged), _remarks(a, b))
