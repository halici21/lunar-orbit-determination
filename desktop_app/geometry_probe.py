"""Geometry preview of a Senaryo form, in a process of its own (it loads SPICE).

Usage: ``geometry_probe.py FORM_JSON``. ``FORM_JSON`` holds the form (``ScenarioModel``
fields). The probe prints one line ``LUNAR_OD_GEOMETRY {json}``
(``services.scenario_geometry.GEOMETRY_SCHEMA``) and exits 0, or exits non-zero with
the error on stderr.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "examples")]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("form", type=Path)
    args = parser.parse_args(argv)
    from models.scenario_model import ScenarioModel
    from services.scenario_geometry import compute_scenario_geometry
    form = json.loads(args.form.read_text(encoding="utf-8"))
    geometry = compute_scenario_geometry(ScenarioModel.from_dict(form))
    print("LUNAR_OD_GEOMETRY " + json.dumps(geometry, ensure_ascii=True, allow_nan=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
