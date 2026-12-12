"""Write one LRO real-data batch fit as a recorded run the desktop Çözüm page opens.

Usage: ``python tools/export_lro_console_record.py OUTPUT_DIR [--study PATH] [--run S1]``.

Input is a Phase 17 F2 study result (default: F2p, the three-day edited refit of
2009-260…262, run S1) and its predeclaration. The study fitted LRO two-way range and
Doppler from the PDS tracking archive with BLS-LM; this tool only copies recorded numbers
into the desktop record format, it computes nothing:

- ``<name>_arc_solutions.csv``: one arc solution, the epoch state ``x0`` (Moon-centred
  J2000, m, m/s) and its difference from the LOLA reconstructed orbit
  (``x0_minus_reference``) as the position/velocity "error";
- ``<name>_convergence.csv``: the iteration history (cost, range RMS, damping, step);
- ``<name>_pass_residuals.csv``: post-fit range residual mean and RMS per pass;
- ``<name>_result_manifest.json`` and the copied predeclaration as its config file.

Every file is written with LF line ends on every platform.

The study result holds no state covariance, no per-update NIS, no truth trajectory and no
epoch as a time value; the record leaves them out so the desktop shows "kayıt yok".
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_STUDY = ROOT / "studies/phase17/results/phase_f2p_lro_three_day_arc_edited.json"
_STATE = ("x_m", "y_m", "z_m", "vx_mps", "vy_mps", "vz_mps")


def _commit_of(path: Path) -> str | None:
    """The commit that last changed ``path``; None if git cannot say."""
    try:
        out = subprocess.run(["git", "log", "-1", "--format=%H", "--", str(path)], cwd=ROOT,
                             capture_output=True, text=True, check=True, timeout=30).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    return out or None


def _write_csv(path: Path, header: list[str], rows: list[list]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def export(study_path: Path, run: str, output: Path, name: str) -> Path:
    study = json.loads(study_path.read_text(encoding="utf-8"))
    record = study["runs"][run]
    predeclaration = ROOT / study["predeclaration"]
    output.mkdir(parents=True, exist_ok=True)
    delta = record["x0_minus_reference"]
    position_error = math.sqrt(sum(v * v for v in delta[:3]))
    velocity_error = math.sqrt(sum(v * v for v in delta[3:6]))
    stations = sorted({str(p["pad"]) for p in record["per_pass"]})
    solutions = output / f"{name}_arc_solutions.csv"
    _write_csv(solutions, ["update_id", "arc_id", "t_s", "station_id", "position_error_m", "velocity_error_mps",
                           "normalized_nis", "accepted", "operational_success", "stop_reason",
                           "observed_station_ids", "start_s", "end_s", *_STATE],
               [[1, 1, 0.0, "", position_error, velocity_error, "", "", "", record["status"], ",".join(stations),
                 0.0, 0.0, *record["x0"]]])
    _write_csv(output / f"{name}_convergence.csv", ["iteration", "cost", "rms_m", "lam", "pos_step_m"],
               [[h["iteration"], h["cost"], h["rms_m"], "" if h.get("lam") is None else h["lam"],
                 "" if h.get("pos_step_m") is None else h["pos_step_m"]] for h in record["history"]])
    _write_csv(output / f"{name}_pass_residuals.csv", ["pass_id", "station_id", "measurement", "n", "mean", "rms", "unit"],
               [[k, p["pad"], "range", p["n"], p["mean_m"], p["rms_m"], "m"]
                for k, p in enumerate(record["per_pass"], start=1)])
    config = output / f"{name}_predeclaration.json"
    # LF on every platform, so the committed record is byte-identical to a fresh export.
    config.write_text(predeclaration.read_text(encoding="utf-8").replace("\r\n", "\n"), encoding="utf-8",
                      newline="\n")
    manifest = {
        "schema": "lunar-od-result-v1",
        "units": {"time": "s", "position": "m", "velocity": "m/s"},
        "origin": "Moon", "frame": "J2000 (Ay merkezli)", "time_scale": "TDB", "epoch": None,
        "record_kind": "arc_solution", "estimator_type": "bls_lm", "state_role": "reference",
        "producer": f"studies/phase17/scripts/phase_f2_lro_od.py ({study_path.stem}, {run})",
        "commit": _commit_of(study_path), "working_tree_dirty": None, "seed": None,
        "config_file": config.name,
        "source_study": {"path": study_path.relative_to(ROOT).as_posix(), "run": run},
        "reference": "LOLA reconstructed LRO orbit (SPK); position/velocity error = x0 - reference at the epoch",
        "not_recorded": ["epoch as a time value (study epoch: first range minus 120 s)", "state covariance",
                         "per-update NIS", "truth trajectory", "arc span"],
    }
    (output / f"{name}_result_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
                                                          encoding="utf-8", newline="\n")
    return solutions


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--study", type=Path, default=DEFAULT_STUDY)
    parser.add_argument("--run", default="S1")
    parser.add_argument("--name", default="lro_f2p_s1")
    args = parser.parse_args()
    print(export(args.study.resolve(), args.run, args.output.resolve(), args.name))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
