"""F3 WP3.5: error-budget rows for the WP3.2 force terms (closes the F3 gate's G3 finding).

Contract checks on docs/development/numerical-core/error_budget.csv against the predeclaration
studies/phase17/configs/wp3_5_error_budget_predeclaration.json (owner approved 2026-12-09):
every WP3.2 term has rows, the TERM_* rows recompute from their committed records, each row follows
its family's status rule, and the rows that existed before WP3.5 are unchanged. No physics is computed.
"""
from __future__ import annotations

import csv
import hashlib
import io
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "studies" / "phase17" / "scripts"
sys.path.insert(0, str(SCRIPTS))

BUDGET = ROOT / "docs" / "development" / "numerical-core" / "error_budget.csv"
WP3_2_TERMS = ("TIDE", "LRP", "EARTH_SHADOW", "SRP_LIGHT_TIME")
#: SHA-256 of the 278 data rows (CSV text, LF line ends) that error_budget.csv held at 7e778fc.
PRE_WP3_5_ROWS_SHA256 = "8d259f58329a87d1ba2df94fd9ec9215ccbbab72244398f2efd1224de59baef2"


def _rows() -> list[dict[str, str]]:
    with BUDGET.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


@pytest.mark.parametrize("term", WP3_2_TERMS)
def test_every_wp3_2_term_has_an_error_budget_row(term: str) -> None:
    """WP3.2 acceptance 'Hata bütçesine satır'; FAILs on 7e778fc (F3 gate G3)."""
    rows = [r for r in _rows() if r["profile"] == f"TERM_{term}"]
    assert rows, f"error_budget.csv has no row for WP3.2 term {term}"


def test_term_rows_recompute_from_their_records() -> None:
    """R1 rule: every TERM_* row equals a regeneration from the committed records (exact text)."""
    import wp3_5_error_budget as G

    committed = [r for r in _rows() if r["profile"].startswith("TERM_")]
    regenerated = [{k: G.format_cell(v) for k, v in row.items()} for row in G.build_rows()]
    assert committed == regenerated


def test_term_rows_follow_the_family_status_rules() -> None:
    rows = [r for r in _rows() if r["profile"].startswith("TERM_")]
    assert len(rows) == 52  # 4 terms x (8 omission + 4 implementation + 1 Orekit), predeclared
    for r in rows:
        family = r["experiment"].split("/")[0]
        if family == "OMISSION":
            assert r["status"] == "DIAGNOSTIC", r
        elif family == "IMPLEMENTATION":
            # PASS iff maximum <= limit; float64 values compared as recorded, no tolerance.
            expected = "PASS" if float(r["maximum"]) <= float(r["limit"]) else "FAIL"
            assert r["status"] == expected, r
            assert r["normalized_maximum"] != ""
        elif family == "OREKIT":
            assert (r["status"], r["maximum"], r["limit"]) == ("NOT_ATTEMPTED", "", "0.001"), r
        else:
            pytest.fail(f"unknown row family {family!r}")
    for term in WP3_2_TERMS:
        families = {r["experiment"].split("/")[0] for r in rows if r["profile"] == f"TERM_{term}"}
        assert families == {"OMISSION", "IMPLEMENTATION", "OREKIT"}, term


def test_pre_wp3_5_rows_are_unchanged() -> None:
    rows = [r for r in _rows() if not r["profile"].startswith("TERM_")]
    assert len(rows) == 278
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()), lineterminator="\n")
    writer.writerows(rows)
    assert hashlib.sha256(buf.getvalue().encode("utf-8")).hexdigest() == PRE_WP3_5_ROWS_SHA256
