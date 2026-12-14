"""Geometry preview of a Senaryo form: truth orbit, station contacts and measurement counts (D5b).

``compute_scenario_geometry`` runs ``examples/run_scenario_config.py`` with the form's own
config and options up to its measurement stage, through the runner's
``measurement_callback``, and stops it there: the preview shows the run's own truth
orbit, visibility mask and measurement arcs, and solves nothing. It loads SPICE, so the
desktop calls it in a separate process (``desktop_app/geometry_probe.py``).

``summarize_geometry`` turns the runner's arrays into a JSON document
(``GEOMETRY_SCHEMA``); ``geometry_from_json`` checks one. Units: s from the run epoch,
m in the MCI J2000 frame. A measurement row holds the observables of
``OBSERVABLES[measurement_type]`` followed by the 1-based station id, the row layout of
``lunar_od.measurements`` and ``lunar_od.two_way_range``.
"""
from __future__ import annotations

import math
import tempfile
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from numpy.typing import NDArray

    from models.scenario_model import ScenarioModel

__all__ = ["GEOMETRY_SCHEMA", "OBSERVABLES", "compute_scenario_geometry", "contact_windows",
           "geometry_from_json", "summarize_geometry"]

GEOMETRY_SCHEMA = "lunar-od-scenario-geometry-v1"
#: Observables of one measurement row (lunar_od.measurements, lunar_od.two_way_range).
OBSERVABLES: dict[str, tuple[str, ...]] = {
    "position": ("menzil", "azimut", "yükseliş"),
    "range_rate": ("menzil", "menzil hızı", "azimut", "yükseliş"),
    "two_way_range": ("iki yönlü menzil",),
}
#: Orbit samples kept for the 3D view; the full grid stays in the run.
_MAX_ORBIT_POINTS = 3000


class _GeometryReady(Exception):
    """Stops the runner at its measurement stage and carries the summary."""

    def __init__(self, summary: dict) -> None:
        super().__init__("geometry ready")
        self.summary = summary


def contact_windows(t_s: NDArray[np.float64], visible: NDArray[np.bool_]) -> list[list[float]]:
    """``[first, last]`` sample times (s) of each run of visible samples."""
    edges = np.diff(np.r_[0, np.asarray(visible, dtype=np.int8), 0])
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1) - 1
    return [[float(t_s[a]), float(t_s[b])] for a, b in zip(starts, stops)]


def _arc_rows(arc: Any, names: Sequence[str], station_column: int) -> dict:
    ids = np.asarray(arc.obs_data)[:, station_column].astype(int) - 1
    rows = {names[i]: int(np.count_nonzero(ids == i)) for i in sorted(set(ids.tolist()))}
    return {"arc_id": int(arc.arc_id), "start_s": float(arc.t_pass_s[0]), "end_s": float(arc.t_pass_s[-1]),
            "rows": int(ids.size), "rows_by_station": rows}


def summarize_geometry(*, t_eval_s: NDArray[np.float64], truth: NDArray[np.float64], stations: Sequence[Any],
                       visibility_mask: NDArray[np.bool_], segments: tuple[Sequence[int], Sequence[int]],
                       arcs: Sequence[Any], measurement_type: str, epoch_utc: str) -> dict:
    """JSON document of one run's measurement stage (``measurement_callback`` arguments)."""
    t = np.asarray(t_eval_s, dtype=float)
    mask = np.asarray(visibility_mask, dtype=bool).reshape(t.size, len(stations))
    names = [station.name for station in stations]
    stride = max(1, math.ceil(t.size / _MAX_ORBIT_POINTS))
    keep = sorted(set(range(0, t.size, stride)) | {t.size - 1})
    arc_rows = [_arc_rows(arc, names, len(OBSERVABLES[measurement_type]) + 1) for arc in arcs]
    totals = {name: sum(arc["rows_by_station"].get(name, 0) for arc in arc_rows) for name in names}
    return {
        "schema": GEOMETRY_SCHEMA, "epoch_utc": epoch_utc, "measurement_type": measurement_type,
        "observables": list(OBSERVABLES[measurement_type]), "frame": "MCI J2000",
        "t_s": t.tolist(), "orbit_t_s": t[keep].tolist(),
        "orbit_m": np.asarray(truth, dtype=float)[keep, :3].tolist(),
        "stations": names, "visibility": mask.T.astype(int).tolist(),
        "contacts": {name: contact_windows(t, mask[:, i]) for i, name in enumerate(names)},
        "segments": [[float(t[a]), float(t[b])] for a, b in zip(*segments)],
        "arcs": arc_rows, "rows_by_station": totals,
    }


def compute_scenario_geometry(model: ScenarioModel) -> dict:
    """Run the form's scenario to its measurement stage and summarize it (loads SPICE)."""
    from lunar_od import scenario_config_from_mapping
    from run_scenario_config import run_configured_scenario
    from services.scenario_execution import execution_payload

    config_mapping, options = execution_payload(model)

    def stop(**geometry: Any) -> None:
        raise _GeometryReady(summarize_geometry(**geometry))

    with tempfile.TemporaryDirectory(prefix="lunar_od_geometry_") as folder:
        config = scenario_config_from_mapping({**config_mapping, "output_dir": folder})
        try:
            run_configured_scenario(config, measurement_seed=options["measurement_seed"],
                                    cold_start_seed=options["cold_start_seed"], manifest_dir=Path(folder),
                                    desktop_options=options, measurement_callback=stop)
        except _GeometryReady as ready:
            return ready.summary
    raise RuntimeError("Koşucu ölçüm aşamasına ulaşmadan bitti; geometri alınamadı.")


def geometry_from_json(document: object) -> dict:
    """``document`` when it is a geometry summary of this schema; ``ValueError`` otherwise."""
    keys = {"schema", "epoch_utc", "measurement_type", "observables", "frame", "t_s", "orbit_t_s", "orbit_m",
            "stations", "visibility", "contacts", "segments", "arcs", "rows_by_station"}
    if not isinstance(document, dict) or set(document) != keys or document["schema"] != GEOMETRY_SCHEMA:
        raise ValueError("Geometri önizlemesi sözleşmesi geçersiz.")
    n, stations = len(document["t_s"]), document["stations"]
    if (len(document["orbit_m"]) != len(document["orbit_t_s"]) or len(document["visibility"]) != len(stations)
            or any(len(row) != n for row in document["visibility"])
            or set(document["rows_by_station"]) != set(stations)):
        raise ValueError("Geometri önizlemesinin dizi boyutları uyuşmuyor.")
    return document
