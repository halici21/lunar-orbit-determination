"""Live preview of a Senaryo form (desktop design brief §9.1, work package D5).

The JSON preview is ``services.scenario_execution.submission_text``: the same function
writes ``submission.json`` when the job is prepared, so the preview and the submitted
JSON are byte-identical for the same inputs.

``scenario_preview`` adds what the runner will use but the form does not set:

* the epoch (UTC) and the initial state, both from ``fixtures/spice_snapshots.json``.
  ``examples/run_scenario_config.py`` always reads that fixture; the orbit designer
  hand-off is a later work package (D5b);
* the measurement and cold-start seeds (``options`` of the submission);
* the truth force-model fingerprint and its terms, built with the same call as Stage B
  of ``run_configured_scenario`` (generation GMs, ``j2_moon`` from the config), so the
  fingerprint equals ``truth.fingerprint`` in the run's force-model manifest;
* the planned arc windows: ``planned_segments`` (the runner's schedule function) on the
  runner's own time grid, ``arange(0, duration_h·3600 + sample_step_s, sample_step_s)``
  of the submitted config. An arc forms only in a window with enough visible samples,
  so the run has at most that many arcs (and at most ``max_arcs``).

The Senaryo model already imports ``lunar_od``; a preview then takes about 1 ms and the
largest valid prescribed plan (365 d, 0.5 h stride) about 60 ms (measured 2026-12-13),
so it runs on the UI thread. Units: SI (m, m/s, s).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache

from services.project_paths import PYTHON_PORT
from services.scenario_execution import planned_segments, submission_text

__all__ = ["FIXTURE_PATH", "FIELD_WIDGETS", "ScenarioPreview", "scenario_preview", "invalid_field"]

FIXTURE_PATH = PYTHON_PORT / "fixtures" / "spice_snapshots.json"

#: Start of a validation message from ``execution_payload`` → the form widget it names.
FIELD_WIDGETS: tuple[tuple[str, str], ...] = (
    ("Koşu adı", "nameEdit"),
    ("duration_days", "durationSpin"),
    ("state_step_s", "stepSpin"),
    ("arc_duration_h", "arcDurSpin"),
    ("arc_stride_h", "arcStrideSpin"),
    ("Görünürlük boşluğu", "gapThreshSpin"),
    ("Planlı yay süresi", "arcDurSpin"),
    ("Durum geçmişi", "stepSpin"),
    ("Planlı pencere sayısı", "arcStrideSpin"),
    ("Seed", "seedSpin"),
    ("Yükselim maskesi", "elevMaskSpin"),
    ("Bu yürütücü single/multi", "networkCombo"),
    ("Yay modu", "arcModeCombo"),
)

#: Canonical force-payload section → its name on the page.
_FORCE_TERMS: tuple[tuple[str, str], ...] = (
    ("lunar_point_mass", "Ay noktasal kütle"), ("earth_third_body", "Dünya üçüncü cisim"),
    ("sun_third_body", "Güneş üçüncü cisim"), ("lunar_j2", "Ay J2"), ("earth_j2", "Dünya J2"),
    ("lunar_harmonics", "Ay küresel harmonikleri"),
)


def invalid_field(message: str) -> str | None:
    """Object name of the form widget a validation message names, if any."""
    return next((widget for prefix, widget in FIELD_WIDGETS if message.startswith(prefix)), None)


@dataclass(frozen=True)
class ScenarioPreview:
    """What the start button would submit, or why it cannot."""
    submission: str | None
    error: str = ""
    error_widget: str | None = None
    epoch_utc: str = ""
    initial_radius_m: float = math.nan
    initial_speed_mps: float = math.nan
    measurement_seed: int | None = None
    cold_start_seed: int | None = None
    force_fingerprint: str = ""
    force_on: tuple[str, ...] = ()
    force_off: tuple[str, ...] = ()
    srp: bool = False
    planned_windows: int | None = None
    window_samples: int | None = None
    arc_limit: int | None = None

    def __post_init__(self) -> None:
        if (self.submission is None) == (not self.error):
            raise ValueError("a preview has either a submission or an error")

    @property
    def valid(self) -> bool:
        return self.submission is not None


@lru_cache(maxsize=1)
def _fixture() -> tuple[str, float, float]:
    """Epoch (UTC) and initial |r| (m), |v| (m/s) of the run fixture."""
    data = json.loads(FIXTURE_PATH.read_text(encoding="utf-8"))
    state = [float(v) for v in data["initial_state"]["state_mci_j2000_m_mps"]]
    return str(data["epoch_utc"]), math.hypot(*state[:3]), math.hypot(*state[3:])


@lru_cache(maxsize=16)
def _force_identity(config_json: str) -> tuple[str, tuple[str, ...], tuple[str, ...], bool]:
    """Truth fingerprint, enabled and disabled terms, and SRP of the config (Stage B call)."""
    from lunar_od import scenario_config_from_mapping
    from lunar_od.ephemeris_generation import gravitational_parameters
    from lunar_od.scenario_config import force_execution_spec_from_scenario_config
    config = scenario_config_from_mapping(json.loads(config_json))
    mu_moon, mu_earth, mu_sun = gravitational_parameters()
    spec = force_execution_spec_from_scenario_config(
        config, mu_moon_m3_s2=mu_moon, mu_earth_m3_s2=mu_earth, mu_sun_m3_s2=mu_sun)
    payload = spec.contract().to_canonical_payload()
    on = tuple(name for key, name in _FORCE_TERMS if payload[key]["enabled"])
    off = tuple(name for key, name in _FORCE_TERMS if not payload[key]["enabled"])
    return spec.fingerprint(), on, off, spec.solar_radiation_pressure is not None


def _plan(config: dict, options: dict) -> tuple[int | None, int | None]:
    """Planned windows and the most sample times in one; ``None`` when visibility decides them."""
    if options["arc_mode"] != "prescribed":
        return None, None
    import numpy as np
    step = config["sample_step_s"]
    times = np.arange(0.0, config["duration_h"] * 3600.0 + step, step)  # run_configured_scenario's t_eval_s
    starts, ends = planned_segments(times, options["arc_duration_h"], options["arc_stride_h"])
    return len(starts), max((end - start + 1 for start, end in zip(starts, ends)), default=0)


def scenario_preview(model) -> ScenarioPreview:
    """Preview of ``model``; an invalid form gives the message and the widget it names."""
    epoch, radius, speed = _fixture()
    fixture = {"epoch_utc": epoch, "initial_radius_m": radius, "initial_speed_mps": speed}
    try:
        text = submission_text(model)
        document = json.loads(text)
        config = {**document["config"], "output_dir": model.output_dir}
        fingerprint, on, off, srp = _force_identity(json.dumps(config, sort_keys=True))
    except (ValueError, TypeError) as exc:  # an opened file can carry values of the wrong type
        return ScenarioPreview(None, str(exc), invalid_field(str(exc)), **fixture)
    windows, samples = _plan(document["config"], document["options"])
    return ScenarioPreview(
        text, **fixture,
        measurement_seed=document["options"]["measurement_seed"],
        cold_start_seed=document["options"]["cold_start_seed"],
        force_fingerprint=fingerprint, force_on=on, force_off=off, srp=srp,
        planned_windows=windows, window_samples=samples, arc_limit=document["options"]["max_arcs"])
