"""Recorded evidence behind the alignment checklist (``services.comparison_alignment``).

One collector per row reads the two records and returns what differs, what is missing and
what is equal. It gives no verdict. An ``Evidence`` keeps three kinds of difference apart:

* ``settings``: a setting of this row differs, by name;
* ``effects``: a recorded outcome differs (states, observation epochs, start draws);
* ``causes``: a setting of another row differs that can produce such an outcome.

Two recorded fields are deliberately not evidence. ``config.initial_error_m_mps`` of the
synthetic tutorial is copied from its base configuration while the run draws its start
error from the seed, so the seed decides. The desktop job does not record its initial
covariance, so that row has no evidence for those runs.

Units: s, m, m/s.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from services.run_environment import RunEnvironment
from services.tracking_results import TrackingResults

__all__ = ["ComparedRun", "Evidence", "JUDGED_FIELDS", "ROW_EVIDENCE", "declared_value"]

#: Settings that define the truth trajectory. They matter when the recorded states differ.
_TRUTH_CONFIG = (
    "epoch_utc", "initial_orbit_moon_pa", "initial_state_m_mps", "rtol", "atol", "propagation_profile",
    "mu_moon_m3_s2", "earth_position_m", "j2_moon", "enable_lunar_harmonics", "lunar_gravity_nmax",
    "lunar_gravity_mmax", "lunar_gravity_model_path", "lunar_gravity_frame", "lunar_gravity_kernel_profile",
    "lunar_gravity_rotation_cadence_s", "enable_earth_j2", "earth_j2_mode", "srp",
)
_TRUTH_OPTIONS = ("ephemeris_step_s",)
_MEASUREMENT_CONFIG = (
    "measurement_type", "sample_step_s", "duration_h", "duration_s", "range_rate_physics", "count_interval_s",
    "uplink_frequency_hz", "turnaround_ratio", "two_way_local_state_model", "station_state_method",
    "counted_doppler_model", "station_clock_offset_s", "station_clock_drift", "clock_reference_time_s",
    "transponder_delay_s", "two_way_range_convention", "apply_light_time", "apply_stellar_aberration",
    "stellar_aberration_model", "measurement_model_profile", "companion_geometry", "media_model",
    "earth_orientation", "sigma_range_m", "sigma_angle_rad",
)
_SCHEDULE_CONFIG = ("sample_step_s", "duration_h", "duration_s")
_SCHEDULE_OPTIONS = ("arc_mode", "arc_duration_h", "arc_stride_h", "min_visibility_samples",
                     "ephemeris_step_s", "max_arcs", "schedule_policy")
_VISIBILITY_CONFIG = ("network",)
_VISIBILITY_OPTIONS = ("elevation_mask_deg", "gap_threshold_s")
#: Settings a collector reads by their meaning, not by their name.
JUDGED_FIELDS = frozenset({"noise", "noise_enabled", "seed", "measurement_seed", "cold_start_seed",
                           "stations_lat_lon_deg", "explicit_prior_std_m_mps"})
_UNKNOWN_TEXT = (None, "", "Bilinmiyor")
_TRUTH_ROLES = frozenset({"truth", "reference"})
_STATE_AXES = ("x_m", "y_m", "z_m", "vx_mps", "vy_mps", "vz_mps")


@dataclass(frozen=True)
class ComparedRun:
    """One side: its record, the settings it ran with and its computing environment."""
    result: TrackingResults
    config: Mapping[str, Any]
    options: Mapping[str, Any]
    force: Mapping[str, Any]
    environment: RunEnvironment | None = None

    @property
    def metadata(self) -> Mapping[str, Any]:
        return self.result.metadata


@dataclass
class Evidence:
    """What one row found (module docstring); every text names its own values."""
    settings: dict[str, str] = field(default_factory=dict)
    effects: list[str] = field(default_factory=list)
    causes: dict[str, str] = field(default_factory=dict)
    missing: list[str] = field(default_factory=list)
    equal: str = ""

    def compare(self, name: str, a: Any, b: Any) -> None:
        """Compare one recorded value; ``None`` on either side means it was not recorded."""
        if a is None or b is None:
            self.missing.append(name)
        elif a != b:
            self.settings[name] = _difference(name, a, b)

    def compare_present(self, names: Sequence[str], a: Mapping[str, Any], b: Mapping[str, Any]) -> bool:
        """Compare the named settings either side holds; False when neither holds any."""
        present = [name for name in names if name in a or name in b]
        for name in present:
            if name not in a or name not in b:
                self.missing.append(name)
            elif a[name] != b[name]:
                self.settings[name] = _difference(name, a[name], b[name])
        return bool(present)

    def add_causes(self, names: Sequence[str], a: Mapping[str, Any], b: Mapping[str, Any]) -> None:
        """Note settings of other rows that differ; a setting one side lacks counts as unset."""
        for name in names:
            if a.get(name) != b.get(name) and name not in self.settings:
                self.causes[name] = _difference(name, a.get(name), b.get(name))


def _difference(name: str, a: Any, b: Any) -> str:
    return f"{name}: {_text(a)} ≠ {_text(b)}"


def _text(value: Any) -> str:
    if value is None or isinstance(value, bool):
        return {None: "boş", True: "açık", False: "kapalı"}[value]
    text = f"{value:g}" if isinstance(value, float) else str(value)
    return text if len(text) <= 40 else text[:39] + "…"


def _kernel_difference(a: ComparedRun, b: ComparedRun) -> str:
    """Text of a recorded kernel or Earth orientation difference; empty when there is none."""
    left, right = a.environment, b.environment
    if left is None or right is None:
        return ""
    if left.earth_orientation != right.earth_orientation:
        return _difference("Dünya yönelimi", left.earth_orientation, right.earth_orientation)
    if left.kernels != right.kernels:
        changed = set(left.kernels) ^ set(right.kernels)
        names = sorted({name for name, _ in changed})
        return "SPICE kernel'leri: " + (_text(", ".join(names)) if names else "yükleme sırası farklı")
    return ""


def _add_truth_causes(found: Evidence, a: ComparedRun, b: ComparedRun) -> None:
    found.add_causes(_TRUTH_CONFIG, a.config, b.config)
    found.add_causes(_TRUTH_OPTIONS, a.options, b.options)
    if a.force.get("truth") != b.force.get("truth"):
        found.causes["truth"] = "kuvvet modeli sözleşmesi (gerçek yörünge) farklı"
    if text := _kernel_difference(a, b):
        found.causes["kernels"] = text


def _add_schedule_causes(found: Evidence, a: ComparedRun, b: ComparedRun) -> None:
    found.add_causes((*_SCHEDULE_CONFIG, *_VISIBILITY_CONFIG), a.config, b.config)
    found.add_causes((*_SCHEDULE_OPTIONS, *_VISIBILITY_OPTIONS), a.options, b.options)
    _add_truth_causes(found, a, b)


def _truth(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    for key in ("epoch", "time_scale", "frame", "origin", "state_role"):
        left, right = (None if run.metadata.get(key) in _UNKNOWN_TEXT else run.metadata[key] for run in (a, b))
        found.compare(key, left, right)
    if not a.result.states or not b.result.states or a.metadata.get("state_role") not in _TRUTH_ROLES:
        found.missing.append("gerçek yörünge durumları")
        return found
    if found.settings or found.missing:
        return found  # the two time axes or frames are not known to be the same
    left, right = ({row["t_s"]: [row[axis] for axis in _STATE_AXES] for row in run.result.states} for run in (a, b))
    common = left.keys() & right.keys()
    changed = [t for t in common if left[t] != right[t]]
    if changed:
        largest = max(math.dist(left[t][:3], right[t][:3]) for t in changed)
        found.effects.append(f"{len(changed)}/{len(common)} ortak epokta farklı, konumda en çok {largest:.3g} m")
        _add_truth_causes(found, a, b)
    elif len(common) < max(2, min(len(left), len(right))):
        found.missing.append(f"ortak epok (yalnız {len(common)})")
    found.equal = f"{len(common)} ortak epokta aynı durum"
    return found


def _schedule(run: ComparedRun) -> tuple[frozenset, int] | None:
    """Recorded observation epochs as a comparable set and their count; None when not recorded."""
    geometry = run.metadata.get("mission_geometry")
    if geometry:
        names = {station["station_id"]: station["name"] for station in geometry["stations"]}
        windows = geometry["windows"]
        return (frozenset((names[w["station_id"]], w["arc_id"], w["start_s"], w["end_s"], w["samples"])
                          for w in windows), sum(w["samples"] for w in windows))
    if run.metadata.get("record_kind") == "ukf_update":
        rows = run.result.updates
        return frozenset(("", r["arc_id"], r["t_s"], r["station_id"], 1) for r in rows), len(rows)
    return None


def _compare_schedule(found: Evidence, a: ComparedRun, b: ComparedRun) -> None:
    left, right = _schedule(a), _schedule(b)
    same_source = bool(a.metadata.get("mission_geometry")) == bool(b.metadata.get("mission_geometry"))
    if left is None or right is None or not same_source:
        found.missing.append("ölçüm epokları")
        return
    if left[0] != right[0]:
        found.effects.append(f"ölçüm epokları farklı: N={left[1]} ve N={right[1]}")
    _add_schedule_causes(found, a, b)
    found.equal = f"{left[1]} ölçüm epoku aynı"


def _measurements(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    if not found.compare_present(_MEASUREMENT_CONFIG, a.config, b.config):
        found.missing.append("ölçüm ayarları")
    found.compare_present(_SCHEDULE_OPTIONS, a.options, b.options)
    _compare_schedule(found, a, b)
    if "earth_position_m" in a.config and "earth_position_m" in b.config:
        found.compare_present(("earth_position_m",), a.config, b.config)  # synthetic Earth, no kernels
    elif a.environment is None or b.environment is None:
        found.missing.append("SPICE kernel'leri")
    elif text := _kernel_difference(a, b):
        found.settings["kernels"] = text
    return found


def _stations(run: ComparedRun) -> Any:
    geometry = run.metadata.get("mission_geometry")
    if geometry:
        return sorted((s["name"], s["lat_deg"], s["lon_deg"], s["alt_m"]) for s in geometry["stations"])
    return run.config.get("stations_lat_lon_deg")


def _visibility(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    found.compare_present(_VISIBILITY_CONFIG, a.config, b.config)
    found.compare_present(_VISIBILITY_OPTIONS, a.options, b.options)
    left, right = _stations(a), _stations(b)
    if left is None or right is None:
        found.missing.append("istasyon konumları")
    elif left != right:
        found.effects.append(f"istasyonlar farklı: {len(left)} ve {len(right)}")
    _compare_schedule(found, a, b)
    found.equal = f"{len(left or ())} istasyon ve ölçüm aralıkları aynı"
    return found


def _noise_flag(run: ComparedRun) -> Any:
    return run.config.get("noise", run.config.get("noise_enabled"))


def _seed(run: ComparedRun, name: str, metadata_name: str) -> Any:
    value = run.options.get(name)
    return run.metadata.get(metadata_name) if value is None else value


def _noise(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    flags = _noise_flag(a), _noise_flag(b)
    if flags == (False, False):
        found.equal = "iki koşuda da gürültü kapalı"
        return found
    found.compare("noise", *flags)
    seeds = tuple(_seed(run, "measurement_seed", "seed") for run in (a, b))
    found.compare("measurement_seed", *seeds)
    found.equal = f"seed {seeds[0]}"
    return found


def _arcs(run: ComparedRun) -> list[int]:
    """Recorded arc numbers in solve order."""
    geometry = run.metadata.get("mission_geometry")
    rows = geometry["windows"] if geometry else run.result.updates
    return sorted({row["arc_id"] for row in rows})


def _moved_draws(a: ComparedRun, b: ComparedRun, handoff: bool) -> list[int]:
    """Arcs that start from another draw: the runner gives draw n to the n-th solved arc.

    With a handoff only the first arc starts from a draw (``run_batch_arc_sequence``).
    """
    left, right = _arcs(a), _arcs(b)
    if handoff:
        return [left[0]] if left[0] != right[0] else []
    return [arc for arc in left if arc in right and left.index(arc) != right.index(arc)]


def _initial_error(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    seeds = tuple(_seed(run, "cold_start_seed", "cold_start_seed") for run in (a, b))
    found.compare("cold_start_seed", *seeds)
    recorded = found.compare_present(("start_mode",), a.config, b.config)
    single = all(run.metadata.get("record_kind") == "ukf_update" and len(_arcs(run)) == 1 for run in (a, b))
    if not recorded and not single:  # one sequential arc has one start, so no mode to record
        found.missing.append("start_mode")
    found.compare_present(("cold_start_scale",), a.options, b.options)
    handoff = a.config.get("start_mode", "cold") != "cold"
    if moved := _moved_draws(a, b, handoff):
        found.effects.append(f"yay {', '.join(map(str, moved))}: aynı seed'in başka çekilişi")
        _add_schedule_causes(found, a, b)
    found.equal = f"seed {seeds[0]}" + (" · yalnız ilk yay; sonrakiler devirle başlar" if handoff else "")
    return found


def _initial_covariance(a: ComparedRun, b: ComparedRun) -> Evidence:
    found = Evidence()
    found.compare("P0", *(run.config.get("explicit_prior_std_m_mps") for run in (a, b)))
    found.compare_present(("start_mode",), a.config, b.config)
    found.equal = "kayıtlı 1σ değerleri aynı"
    return found


ROW_EVIDENCE: dict[str, Callable[[ComparedRun, ComparedRun], Evidence]] = {
    "truth": _truth, "measurements": _measurements, "visibility": _visibility, "noise_seed": _noise,
    "initial_error": _initial_error, "initial_covariance": _initial_covariance,
}


def declared_value(run: ComparedRun, variable: str) -> Any:
    """The recorded value of a declared variable; ``None`` when the run did not record it."""
    if variable == "measurement_seed":
        return _seed(run, "measurement_seed", "seed")
    return _noise_flag(run) if variable == "noise" else run.config.get(variable)
