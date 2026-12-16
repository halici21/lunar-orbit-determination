"""Replace the published walkthrough with a verified new recording.

    python tools/curate_walkthrough.py outputs/desktop-recording

Writes the video, two of its pictures and the two runs that it shows to
``docs/media/desktop`` and the hashes of every file there to ``recording.json``, which
``tools/check_repository.py`` checks. ``docs/media/desktop/data`` is a separate record: tests
and page captures read it, and this tool leaves it as it is.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "docs" / "media" / "desktop"
VIDEO_NAME, RUNS_FOLDER = "desktop-walkthrough.mp4", "walkthrough_data"
#: Published picture → the frame of the recording: Çözüm after the run, and Karşılaştır.
PICTURES = {"preview.png": "15.0s.png", "comparison.png": "38.0s.png"}

__all__ = ["PICTURES", "curate"]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verified_runs(report: dict) -> list[Path]:
    """The result files of the recording; stop when one changed or a file names the user's folder."""
    artifacts: list[Path] = []
    for name in report["result_sources"]:
        result = Path(name)
        if _sha256(result) != report["result_sha256"][result.name]:
            raise ValueError(f"Recorded result changed: {result.name}")
        artifacts.extend(sorted(result.parent.glob(result.name.removesuffix("_ukf_updates.csv") + "*")))
    for path in artifacts:
        if Path.home().name.lower().encode() in path.read_bytes().lower():
            raise ValueError(f"{path.name} contains the name of the user's folder")
    return artifacts


def curate(source: Path, destination: Path = DESTINATION) -> None:
    """Verify the recording in ``source`` and publish it to ``destination``."""
    report_path, video = source / "recording.json", source / VIDEO_NAME
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if _sha256(video) != report["video_sha256"]:
        raise ValueError("The video is not the recorded one")
    if report["source"]["git_dirty"]:
        raise ValueError("The recording shows uncommitted code; commit and record again")
    for name, expected in report["source"]["source_sha256"].items():
        if _sha256(ROOT / name) != expected:
            raise ValueError(f"Recorded producer changed: {name}")
    artifacts = _verified_runs(report)
    runs = destination / RUNS_FOLDER
    shutil.rmtree(runs, ignore_errors=True)
    runs.mkdir(parents=True)
    for path in artifacts:
        shutil.copy2(path, runs / path.name)
    shutil.copy2(video, destination / VIDEO_NAME)
    for name, frame in PICTURES.items():
        shutil.copy2(source / "frames" / frame, destination / name)
    report["original_capture_record_sha256"] = _sha256(report_path)
    report["result_sources"] = [f"{RUNS_FOLDER}/{Path(name).name}" for name in report["result_sources"]]
    report["artifact_sha256"] = {path.relative_to(destination).as_posix(): _sha256(path)
                                 for path in sorted(destination.rglob("*"))
                                 if path.is_file() and path.name != "recording.json"}
    (destination / "recording.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Published {video.stat().st_size:,}-byte real recording and {len(artifacts)} files of its runs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path)
    curate(parser.parse_args().source)
