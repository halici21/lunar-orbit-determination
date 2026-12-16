"""Live preview of a Senaryo form (desktop design brief §9.1, work package D5).

The JSON preview is ``services.scenario_execution.submission_text``. ``prepare_desktop_job``
writes the same text as ``submission.json``, so for the same form the preview and that file
are byte-identical (UTF-8). The job runs ``job.json``, which ``prepare_desktop_job`` builds
from the same ``execution_payload`` and adds the run identity to.

``scenario_preview`` adds what the runner will use but the form does not set:

* the epoch (UTC) and the initial state: the form's own (D5b, ``initial_orbit_form``) or,
  when the form names none, those of ``fixtures/spice_snapshots.json``;
* the measurement and cold-start seeds (``options`` of the submission);
* the truth force-model fingerprint and its terms, built with the same call as Stage B
  of ``run_configured_scenario`` (generation GMs, ``j2_moon`` from the config), so the
  fingerprint equals ``truth.fingerprint`` in the run's force-model manifest;
* the planned arc windows: ``planned_segments`` (the runner's schedule function) on the
  runner's own time grid (``runner_time_grid``). The runner skips a window with fewer
  than ``min_visibility_samples`` samples (visible or not) and a window with no visible
  sample, and stops when no arc is left. So the run has at most that many arcs (and at
  most ``max_arcs``), and a plan in which no window has enough samples is invalid here.

Timing (measured 2026-12-14 on the development PC; numbers in
``docs/development/records/desktop/desktop-scenario-preview-d5_2026-12-14.md``): with the
plan cached a preview takes 0.2–1.2 ms. The plan is cached per duration, step, arc duration
and arc stride. The largest plan within the form's spin limits (365 d, 0.5 h arcs every
0.5 h: 17 520 windows) takes about 50 ms once. An opened file is not held to those limits:
about 250 000 windows take about 0.7 s once. The preview runs on the UI thread.
Units: SI (m, m/s, s); a ``_h`` name is in hours.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache
from typing import TYPE_CHECKING

from services.initial_orbit_form import normalized_initial_conditions
from services.project_paths import PYTHON_PORT
from services.scenario_execution import planned_segments, runner_time_grid, submission_text

if TYPE_CHECKING:
    from models.scenario_model import ScenarioModel

__all__ = ["FIXTURE_PATH", "FIELD_WIDGETS", "ScenarioPreview", "scenario_preview", "invalid_field"]

FIXTURE_PATH = PYTHON_PORT / "fixtures" / "spice_snapshots.json"

#: Start of a validation message → the form widget it names. The messages come from
#: ``execution_payload`` and ``submission_text`` (Turkish), the plan check below, and the
#: cross-field rules of ``scenario_config_from_mapping`` that the form's choices can reach
#: (English). A message about a field that is not on the form names no widget.
FIELD_WIDGETS: tuple[tuple[str, str], ...] = (
    ("Koşu adı", "nameEdit"),
    ("Epok", "epochEdit"),
    ("Başlangıç yörüngesi", "initial_value"),
    ("Açıklama", "descEdit"),
    ("Çıktı klasörü", "outputDirEdit"),
    ("duration_days", "durationSpin"),
    ("state_step_s", "stepSpin"),
    ("arc_duration_h", "arcDurSpin"),
    ("arc_stride_h", "arcStrideSpin"),
    ("Görünürlük boşluğu", "gapThreshSpin"),
    ("Planlı yay süresi", "arcDurSpin"),
    ("Planlı yay penceresi", "arcDurSpin"),
    ("Durum geçmişi", "stepSpin"),
    ("Planlı pencere sayısı", "arcStrideSpin"),
    ("Seed", "seedSpin"),
    ("Yükselim maskesi", "elevMaskSpin"),
    ("Bu yürütücü single/multi", "networkCombo"),
    ("Yay modu", "arcModeCombo"),
    ("sqrt_formal start_mode", "startModeCombo"),
    ("non-geometric range_rate_physics", "rrPhysicsCombo"),
    ("measurement_model_profile=", "lightTimeCheck"),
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
    initial_orbit: dict | None = None
    measurement_seed: int | None = None
    cold_start_seed: int | None = None
    force_fingerprint: str = ""
    force_on: tuple[str, ...] = ()
    force_off: tuple[str, ...] = ()
    srp: bool = False
    planned_windows: int | None = None
    window_samples: int | None = None
    arc_limit: int | None = None
    min_arc_samples: int | None = None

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


@lru_cache(maxsize=8)
def _plan(duration_h: float, step_s: float, arc_duration_h: float, arc_stride_h: float) -> tuple[int, int]:
    """Planned windows and the most samples in one, on the runner's grid."""
    starts, ends = planned_segments(runner_time_grid(duration_h, step_s), arc_duration_h, arc_stride_h)
    return len(starts), max((end - start + 1 for start, end in zip(starts, ends)), default=0)


def _planned_arcs(config: dict, options: dict) -> tuple[int | None, int | None]:
    """Planned windows and the most samples in one; ``None`` when visibility decides them.

    Raises ``ValueError`` when no window can become an arc: the run would stop with
    "ölçüm yayı oluşmadı" after the truth propagation.
    """
    if options["arc_mode"] != "prescribed":
        return None, None
    windows, samples = _plan(config["duration_h"], config["sample_step_s"],
                             options["arc_duration_h"], options["arc_stride_h"])
    if windows == 0:
        raise ValueError(f"Planlı yay penceresi oluşmuyor: {options['arc_duration_h']:g} sa yay süresi, "
                         "koşunun örnek aralığından uzun.")
    if samples < options["min_visibility_samples"]:
        raise ValueError(f"Planlı yay penceresi en çok {samples} örnek içeriyor; yay için en az "
                         f"{options['min_visibility_samples']} örnek gerekir. Yay süresini uzatın "
                         "veya örnek adımını kısaltın.")
    return windows, samples


def scenario_preview(model: ScenarioModel) -> ScenarioPreview:
    """Preview of ``model``; an invalid form gives the message and the widget it names."""
    epoch, radius, speed = _fixture()
    try:  # only a checked orbit is summarized; the error itself comes from submission_text below
        orbit = (normalized_initial_conditions(model.epoch_utc, model.initial_orbit) or (None, None))[1]
    except (ValueError, TypeError):
        orbit = None
    fixture = {"epoch_utc": model.epoch_utc if isinstance(model.epoch_utc, str) else epoch,
               "initial_radius_m": radius, "initial_speed_mps": speed, "initial_orbit": orbit}
    try:
        text = submission_text(model)
        document = json.loads(text)
        config, options = document["config"], document["options"]
        fingerprint, on, off, srp = _force_identity(
            json.dumps({**config, "output_dir": model.output_dir}, sort_keys=True))
        windows, samples = _planned_arcs(config, options)
    except (ValueError, TypeError) as exc:  # an opened file can carry values of the wrong type
        return ScenarioPreview(None, str(exc), invalid_field(str(exc)), **fixture)
    return ScenarioPreview(
        text, **fixture,
        measurement_seed=options["measurement_seed"], cold_start_seed=options["cold_start_seed"],
        force_fingerprint=fingerprint, force_on=on, force_off=off, srp=srp,
        planned_windows=windows, window_samples=samples, arc_limit=options["max_arcs"],
        min_arc_samples=options["min_visibility_samples"])
