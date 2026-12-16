"""The walkthrough recording: its steps, the publishing checks and the published record (no Qt)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import curate_walkthrough as curation  # noqa: E402
import record_desktop_walkthrough as recording  # noqa: E402

RUN = "tutorial_seed_41000"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _recording(folder: Path, **changes: object) -> Path:
    """A small recording folder with one run; ``changes`` replace fields of its record."""
    (folder / "frames").mkdir(parents=True)
    for frame in curation.PICTURES.values():
        (folder / "frames" / frame).write_bytes(frame.encode())
    video, result = folder / curation.VIDEO_NAME, folder / f"{RUN}_ukf_updates.csv"
    video.write_bytes(b"video")
    result.write_text("update_id\n1\n", encoding="utf-8")
    (folder / f"{RUN}_config.json").write_text("{}", encoding="utf-8")
    report = {"video_sha256": _sha256(video), "result_sources": [str(result)],
              "result_sha256": {result.name: _sha256(result)},
              "source": {"git_dirty": False, "source_sha256": {}}, **changes}
    (folder / "recording.json").write_text(json.dumps(report), encoding="utf-8")
    return folder


def test_the_steps_run_in_order_and_exist():
    times = [step.at_s for step in recording.STEPS]
    assert times == sorted(times) and len(set(times)) == len(times)
    assert all(callable(getattr(recording.Recorder, step.name)) for step in recording.STEPS)
    with pytest.raises(ValueError, match="outside the recording"):
        recording.Step(recording.DURATION_S, "archive", "")


def test_the_published_pictures_are_frames_of_the_recording():
    # A frame file is written every half second and is named after its time.
    for name in curation.PICTURES.values():
        seconds = float(name.removesuffix("s.png"))
        assert seconds < recording.DURATION_S and (2 * seconds).is_integer() and name == f"{seconds:04.1f}s.png"


def test_publishing_replaces_the_recording_and_keeps_the_other_records(tmp_path):
    destination = tmp_path / "published"
    for old in ("data/kept.csv", f"{curation.RUNS_FOLDER}/old.csv"):
        (destination / old).parent.mkdir(parents=True)
        (destination / old).write_text("old", encoding="utf-8")
    curation.curate(_recording(tmp_path / "new"), destination)
    report = json.loads((destination / "recording.json").read_text(encoding="utf-8"))
    files = {path.relative_to(destination).as_posix(): _sha256(path) for path in destination.rglob("*")
             if path.is_file() and path.name != "recording.json"}
    assert report["artifact_sha256"] == files
    assert set(files) == {"data/kept.csv", curation.VIDEO_NAME, *curation.PICTURES,
                          f"{curation.RUNS_FOLDER}/{RUN}_config.json", f"{curation.RUNS_FOLDER}/{RUN}_ukf_updates.csv"}


@pytest.mark.parametrize("changes, message", [
    ({"video_sha256": "0"}, "not the recorded one"),
    ({"source": {"git_dirty": True, "source_sha256": {}}}, "uncommitted"),
    ({"source": {"git_dirty": False, "source_sha256": {"README.md": "0"}}}, "producer changed"),
    ({"result_sha256": {f"{RUN}_ukf_updates.csv": "0"}}, "result changed"),
])
def test_publishing_refuses_a_recording_that_does_not_match_its_record(tmp_path, changes, message):
    with pytest.raises(ValueError, match=message):
        curation.curate(_recording(tmp_path / "new", **changes), tmp_path / "published")
    assert not (tmp_path / "published").exists()


def test_publishing_refuses_a_run_that_names_the_user_folder(tmp_path, monkeypatch):
    source = _recording(tmp_path / "new")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: cls("somebody")))
    (source / f"{RUN}_config.json").write_text('{"folder": "C:/Users/Somebody/run"}', encoding="utf-8")
    with pytest.raises(ValueError, match="user's folder"):
        curation.curate(source, tmp_path / "published")
