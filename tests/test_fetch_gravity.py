"""tools/fetch_gravity.py: each gravity file is placed only when its SHA-256 matches (REQ-SW-003)."""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path
import sys

from lunar_od.project_paths import GRAVITY_FIELD_FILES

ROOT = Path(__file__).resolve().parents[1]
NO_DOWNLOAD = "https://invalid.invalid/none/"


def _tool():
    spec = importlib.util.spec_from_file_location("fetch_gravity", ROOT / "tools" / "fetch_gravity.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # dataclasses resolve string annotations through sys.modules
    spec.loader.exec_module(module)
    return module


def _spec(tool, relative: str, payload: bytes):
    return tool.GravityFile("stand-in", Path(relative), hashlib.sha256(payload).hexdigest(), len(payload))


def test_pinned_files_are_the_layout_the_tests_read():
    tool = _tool()
    assert {spec.name: spec.relative_path for spec in tool.FILES} == GRAVITY_FIELD_FILES
    assert tool.GRGM1200A.sha256 == "fa04c3dce9376948ad243f3df74144e2602f12d183ea4d179604ed0a79da7ded"
    assert tool.GRGM1200A.size_bytes == 88_059_844


def test_verified_source_copy_is_placed_and_reused(tmp_path):
    tool = _tool()
    payload = b"GL1800F stand-in\n"
    spec = _spec(tool, "gl1800f/stand_in.tab", payload)
    source = tmp_path / "src"
    (source / spec.relative_path).parent.mkdir(parents=True)
    (source / spec.relative_path).write_bytes(payload)
    dest = tmp_path / "dest"
    assert tool.assemble(dest, (source,), NO_DOWNLOAD, (spec,)) == []
    assert (dest / spec.relative_path).read_bytes() == payload
    assert tool.assemble(dest, (), NO_DOWNLOAD, (spec,)) == []  # cache hit, no download


def test_flat_source_directory_is_accepted_after_a_hash_check(tmp_path):
    """The owner's _archive/data/ holds gggrx_1200a_sha.tab without the grgm1200a/ folder."""
    tool = _tool()
    payload = b"GRGM1200A stand-in\n"
    spec = _spec(tool, "grgm1200a/stand_in.tab", payload)
    empty, flat = tmp_path / "empty", tmp_path / "flat"
    empty.mkdir()
    flat.mkdir()
    (flat / "stand_in.tab").write_bytes(payload)
    dest = tmp_path / "dest"
    assert tool.assemble(dest, (empty, flat), NO_DOWNLOAD, (spec,)) == []
    assert (dest / spec.relative_path).read_bytes() == payload


def test_wrong_bytes_fail_and_leave_nothing(tmp_path):
    tool = _tool()
    spec = _spec(tool, "grgm1200a/served.tab", b"expected")
    served = tmp_path / "served"
    served.mkdir()
    (served / "served.tab").write_bytes(b"tampered")
    dest = tmp_path / "dest"
    problems = tool.assemble(dest, (), served.as_uri() + "/", (spec,))
    assert len(problems) == 1 and "is not the pinned" in problems[0]
    assert not (dest / spec.relative_path).exists()
    assert not list((dest / spec.relative_path).parent.glob("*.part"))


def test_one_missing_file_fails_the_tool_even_when_another_is_placed(tmp_path, monkeypatch):
    tool = _tool()
    good = _spec(tool, "gl1800f/good.tab", b"good")
    absent = _spec(tool, "grgm1200a/absent.tab", b"absent")
    source = tmp_path / "src"
    source.mkdir()
    (source / "good.tab").write_bytes(b"good")
    monkeypatch.setattr(tool, "FILES", (good, absent))
    dest = tmp_path / "dest"
    assert tool.main(["--dest", str(dest), "--source-dir", str(source),
                      "--base-url", (tmp_path / "nowhere").as_uri() + "/"]) == 1
    assert (dest / good.relative_path).read_bytes() == b"good"
    assert not (dest / absent.relative_path).exists()


def test_unreachable_source_fails(tmp_path):
    tool = _tool()
    spec = _spec(tool, "grgm1200a/absent.tab", b"expected")
    problems = tool.assemble(tmp_path / "dest", (), (tmp_path / "nowhere").as_uri() + "/", (spec,))
    assert len(problems) == 1 and "download" in problems[0]
