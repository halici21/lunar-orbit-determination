"""tools/fetch_gravity.py: the gravity file is placed only when its SHA-256 matches (REQ-SW-003)."""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _tool(monkeypatch, payload: bytes):
    spec = importlib.util.spec_from_file_location("fetch_gravity", ROOT / "tools" / "fetch_gravity.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "SHA256", hashlib.sha256(payload).hexdigest())
    monkeypatch.setattr(module, "SIZE_BYTES", len(payload))
    return module


def test_verified_source_copy_is_placed_and_reused(tmp_path, monkeypatch):
    payload = b"GL1800F stand-in\n"
    tool = _tool(monkeypatch, payload)
    source = tmp_path / "src"
    (source / tool.RELATIVE_PATH).parent.mkdir(parents=True)
    (source / tool.RELATIVE_PATH).write_bytes(payload)
    dest = tmp_path / "dest"
    assert tool.assemble(dest, source, url="https://invalid.invalid/none") is None
    assert (dest / tool.RELATIVE_PATH).read_bytes() == payload
    assert tool.assemble(dest, None, url="https://invalid.invalid/none") is None  # cache hit, no download


def test_wrong_bytes_fail_and_leave_nothing(tmp_path, monkeypatch):
    tool = _tool(monkeypatch, b"expected")
    served = tmp_path / "served.tab"
    served.write_bytes(b"tampered")
    dest = tmp_path / "dest"
    problem = tool.assemble(dest, None, url=served.as_uri())
    assert problem is not None and "is not the pinned" in problem
    assert not (dest / tool.RELATIVE_PATH).exists()
    assert not list((dest / tool.RELATIVE_PATH).parent.glob("*.part"))
    assert tool.main(["--dest", str(dest), "--url", served.as_uri()]) == 1


def test_unreachable_source_fails(tmp_path, monkeypatch):
    tool = _tool(monkeypatch, b"expected")
    problem = tool.assemble(tmp_path / "dest", None, url=(tmp_path / "absent.tab").as_uri())
    assert problem is not None and "download" in problem
