"""Source metadata: the ``@source`` links of ``lunar_od`` and ``tools/export_references.py`` (L7).

Contract: docs/development/source-metadata.md. Every link names an entry of ``docs/references.bib``,
and a decorator returns the object it was given, so a marked function computes what it did before.
"""
from __future__ import annotations

import ast
import hashlib
from pathlib import Path
import re
import sys

import pytest

from lunar_od import (arc_handoff, lunar_tide, media, odf, orbit_frame, solid_tide, station_frames, station_time,
                      tail_probability, tnf_doppler, trk234, units)
from lunar_od._scimeta import metadata_of, scientific_method, source

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import export_references as export  # noqa: E402
import source_files  # noqa: E402

MARKED = {
    "lunar_od.arc_handoff.map_fit": arc_handoff.map_fit,
    "lunar_od.lunar_tide.tide_degree_acceleration": lunar_tide.tide_degree_acceleration,
    "lunar_od.media.iono_delay": media.iono_delay_m,
    "lunar_od.media.niell_mapping": media.niell_mapping,
    "lunar_od.media.refraction_coefficients": media.refraction_coefficients,
    "lunar_od.media.single_layer_mapping": media.single_layer_mapping,
    "lunar_od.media.zhd_iers": media.zhd_iers,
    "lunar_od.odf.read_odf": odf.read_odf,
    "lunar_od.orbit_frame.state_jacobian": orbit_frame.orbit_frame_state_jacobian,
    "lunar_od.solid_tide.displacement": solid_tide.solid_tide_displacement_ecef,
    "lunar_od.station_frames.helmert_parameters": station_frames.helmert_parameters,
    "lunar_od.station_frames.itrf2020_to_itrf93": station_frames.itrf2020_to_itrf93,
    "lunar_od.station_time.dtdb": station_time.dtdb,
    "lunar_od.station_time.spice_utc_chain_tdb_seconds": station_time.spice_utc_chain_tdb_seconds,
    "lunar_od.station_time.tai_minus_utc": station_time.tai_minus_utc,
    "lunar_od.station_time.utc_to_tdb_seconds": station_time.utc_to_tdb_seconds,
    "lunar_od.tail_probability.chi2_log_sf": tail_probability.chi2_log_sf,
    "lunar_od.tnf_doppler.doppler_hz": tnf_doppler.CountInterval.doppler_hz,
    "lunar_od.tnf_doppler.form_count_intervals": tnf_doppler.form_count_intervals,
    "lunar_od.tnf_doppler.range_rate_mps": tnf_doppler.CountInterval.range_rate_mps,
    "lunar_od.trk234.read_tnf": trk234.read_tnf,
    "lunar_od.units.deg_to_rad": units.deg_to_rad,
    "lunar_od.units.km_to_m": units.km_to_m,
}


def _bibliography() -> dict[str, dict[str, str]]:
    return export.parse_bibtex((ROOT / "docs" / "references.bib").read_text(encoding="utf-8"))


def _first_arguments(decorator: str) -> list[tuple[str, str]]:
    """(file, first argument) of every use of ``decorator`` in the package, read without importing it."""
    found = []
    for path in sorted((ROOT / "src" / "lunar_od").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            for call in getattr(node, "decorator_list", []):
                if isinstance(call, ast.Call) and getattr(call.func, "id", "") == decorator:
                    found.append((path.name, ast.literal_eval(call.args[0])))
    return found


def test_every_link_names_an_entry_of_the_bibliography():
    known = {record["reference_id"] for record in export.build_store(_bibliography())}
    links = _first_arguments("source")
    assert links
    assert [link for link in links if link[1] not in known] == []


def test_method_identifiers_are_unique():
    identifiers = [name for _, name in _first_arguments("scientific_method")]
    assert sorted(identifiers) == sorted(set(identifiers))
    assert set(MARKED) == set(identifiers)


@pytest.mark.parametrize("method_id", sorted(MARKED))
def test_a_marked_function_carries_its_method_and_a_read_locator(method_id: str):
    metadata = metadata_of(MARKED[method_id])
    assert metadata is not None and metadata["method"]["method_id"] == method_id
    assert metadata["sources"]
    assert all(link["where"] and link["review"] == "equation_read" for link in metadata["sources"])


def test_the_decorators_return_the_same_object():
    def double(x: float) -> float:
        return 2.0 * x

    marked = scientific_method("lunar_od.test.double", operation="test.double")(
        source("REF-MORE1978", where=None)(double))
    assert marked is double and marked(1.5) == 3.0


def test_a_link_without_a_locator_can_only_be_pending():
    with pytest.raises(ValueError, match="pending"):
        source("REF-MORE1978", where=None, review="equation_read")


def test_the_bibliography_is_read_completely():
    entries = _bibliography()
    store = export.build_store(entries)
    assert sorted(record["aliases"][0] for record in store) == sorted(entries)
    text = " ".join(str(record["title"]) + " ".join(record["authors"]) for record in store)
    assert not set(text) & set("\\{}")


def test_one_entry_is_converted_with_its_accents_and_identifiers():
    text = ('@article{a_key2020,\n  author = {Mor{\\\'e}, J. and {Jet and Co} and S{\\"a}rkk{\\"a}, S.},\n'
            "  title = {The {LM} method},\n  year = 2020,\n  doi = {10.1000/x},\n}\n")
    (record,) = export.build_store(export.parse_bibtex(text))
    assert record["reference_id"] == "REF-A-KEY2020" and record["aliases"] == ["a_key2020"]
    assert record["authors"] == ["Mor\u00e9, J.", "Jet and Co", "S\u00e4rkk\u00e4, S."]
    assert record["title"] == "The LM method" and record["year"] == 2020
    assert record["identifiers"] == {"doi": "10.1000/x"}


@pytest.mark.parametrize(("text", "message"), [
    ("@misc{a,\n  title = {A},\n@misc{b,\n  title = {B},\n}\n", "unbalanced braces"),
    ("@misc{a,\n  title = {A},\n}\n@misc{a,\n  title = {B},\n}\n", "appears twice"),
    ("@misc{a,\n  title = {A}\n  stray text\n}\n", "unread text"),
    ("@misc{a_b,\n  title = {A},\n}\n@misc{a-b,\n  title = {B},\n}\n", "same identifier"),
    ("@misc{a,\n  year = {2020},\n}\n", "no title"),
])
def test_a_defective_bibliography_is_refused(text: str, message: str):
    with pytest.raises(export.BibliographyError, match=message):
        export.build_store(export.parse_bibtex(text))


def test_every_cited_source_has_a_recorded_file_that_was_read():
    entries = source_files.records()
    keys = {export.reference_id(str(entry["key"])) for entry in entries}
    assert {str(entry["key"]) for entry in entries} <= set(_bibliography())
    assert keys == {reference for _, _, reference, _ in source_files.links()}
    for entry in entries:
        assert set(entry) == {"key", "url", "downloaded", "bytes", "sha256", "read"}
        assert re.fullmatch(r"[0-9a-f]{64}", str(entry["sha256"])) and str(entry["url"]).startswith("https://")
        assert int(str(entry["bytes"])) > 1000 and entry["read"]     # a 236-byte error page is not a source
    digests = [entry["sha256"] for entry in entries]
    assert len(set(digests)) == len(digests)


def test_a_changed_or_absent_copy_of_a_source_is_reported(tmp_path: Path):
    entries: list[dict[str, object]] = [{"sha256": hashlib.sha256(text).hexdigest()} for text in (b"one", b"two")]
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "any-name.pdf").write_bytes(b"one")
    (tmp_path / "two.pdf").write_bytes(b"two, changed")
    assert source_files.missing(entries, tmp_path) == entries[1:]


def test_the_list_of_links_has_the_reviews_of_the_marked_functions():
    attached = [(link["reference_id"], link["review"]) for function in MARKED.values()
                for link in (metadata_of(function) or {})["sources"]]
    assert sorted((reference, review) for _, _, reference, review in source_files.links()) == sorted(attached)
