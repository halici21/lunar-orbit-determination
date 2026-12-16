"""Persist reproducible desktop jobs and translate the form's field names."""
from __future__ import annotations

import json
import math
import re
import uuid
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray

    from models.scenario_model import ScenarioModel


def cold_start_seed_for(random_seed: int) -> int:
    """CFG-09: the cold-start perturbation must not reuse the noise stream.

    The form's seed stays the measurement-noise seed (earlier desktop runs keep
    their noise realization); the cold-start seed is an independent child of it.
    """
    import numpy as np

    return int(np.random.SeedSequence(random_seed).spawn(1)[0].generate_state(1)[0])


def reconcile_saved_options(derived: dict, saved) -> dict | None:
    """The options a saved job ran with, or None when they do not follow from its form.

    Jobs saved before X-11 used the form seed for the cold start as well; they stay
    valid and replay with their recorded seeds.
    """
    if saved == derived:
        return saved
    if saved == {**derived, "cold_start_seed": derived["measurement_seed"]}:
        return saved
    return None


def _is_real(value: object) -> bool:
    """A finite ``int`` or ``float`` that is not a ``bool``."""
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _is_int(value: object) -> bool:
    """An ``int`` that is not a ``bool``."""
    return isinstance(value, int) and not isinstance(value, bool)


def _check_choices(model: ScenarioModel) -> None:
    """Run name, network, arc mode and visibility: what this executor supports."""
    if not re.fullmatch(r"[\w.-]{1,100}", model.name) or model.name in {".", ".."}:
        raise ValueError("Koşu adı yalnızca harf, rakam, nokta, alt çizgi ve tire içerebilir.")
    if model.network_name not in {"single", "multi"}:
        raise ValueError("Bu yürütücü single/multi ağlarını destekliyor. Özel istasyon ağı henüz bağlanmadı.")
    if model.arc_mode not in {"prescribed", "visibility"}:
        raise ValueError("Yay modu prescribed veya visibility olmalı.")
    if model.visibility_enabled is not True:
        raise ValueError("Bu yürütücü gerçek istasyon görünürlüğünü kullanır; görünürlüğü kapatma desteklenmiyor.")


def _check_times(model: ScenarioModel) -> None:
    """Durations and steps are finite and positive; the visibility gap is not negative."""
    for key in ("duration_days", "state_step_s", "ephemeris_step_s", "arc_duration_h", "arc_stride_h"):
        value = getattr(model, key)
        if not _is_real(value) or value <= 0:
            raise ValueError(f"{key} sonlu ve pozitif olmalı.")
    if not _is_real(model.gap_threshold_s) or model.gap_threshold_s < 0:
        raise ValueError("Görünürlük boşluğu sonlu ve negatif olmayan bir süre olmalı.")


def _check_time_limits(model: ScenarioModel) -> None:
    """The arc fits its stride; the state history and the planned windows stay in their limits."""
    from lunar_od.units import days_to_h, days_to_s, h_to_s

    if model.arc_mode == "prescribed" and model.arc_duration_h > model.arc_stride_h:
        raise ValueError("Planlı yay süresi yay adımından uzun olamaz.")
    if days_to_s(model.duration_days) / model.state_step_s > 249999:
        raise ValueError("Durum geçmişi 250.000 kayıt görüntüleme sınırını aşıyor; örnek adımını artırın.")
    if model.arc_mode == "prescribed":
        # planned_segments' own limit, on the runner's grid: it ends up to one step past the duration.
        grid_end_s = float(runner_time_grid(days_to_h(model.duration_days), model.state_step_s)[-1])
        if grid_end_s / h_to_s(model.arc_stride_h) > 250000:
            raise ValueError("Planlı pencere sayısı 250.000 sınırını aşıyor; yay adımını artırın.")


def _check_counts(model: ScenarioModel) -> None:
    """Seed, arc sample minimum and arc limit."""
    if not _is_int(model.random_seed) or not 0 <= model.random_seed < 2**32:
        raise ValueError("Seed 0 ile 2^32−1 arasında tam sayı olmalı.")
    if not _is_int(model.min_visibility_samples) or model.min_visibility_samples < 2:
        raise ValueError("En az iki yay örneği gerekli.")
    if model.max_arcs is not None and (not _is_int(model.max_arcs) or model.max_arcs < 1):
        raise ValueError("max_arcs pozitif tam sayı olmalı.")


def _check_mask(model: ScenarioModel) -> None:
    """Elevation mask in [0, 90) degrees; a bool passes as before, only the range is checked."""
    mask = model.elevation_mask_deg
    if not isinstance(mask, (int, float)) or not math.isfinite(mask) or not 0 <= mask < 90:
        raise ValueError("Yükselim maskesi 0–90 derece arasında olmalı.")


def execution_payload(model: ScenarioModel) -> tuple[dict, dict]:
    """Return canonical backend config + explicit desktop scheduling options."""
    for check in (_check_choices, _check_times, _check_time_limits, _check_counts, _check_mask):
        check(model)
    from services.initial_orbit_form import normalized_initial_conditions
    initial = normalized_initial_conditions(model.epoch_utc, model.initial_orbit)
    config = {
        "name": model.name, "measurement_type": model.measurement_type,
        "estimator_type": model.estimator_type, "start_mode": model.start_mode,
        "network": model.network_name, "duration_h": model.duration_days * 24,
        "sample_step_s": model.state_step_s, "noise": model.noise_enabled,
        "bias_mode": None if model.bias_mode == "none" else model.bias_mode,
        "max_iter": model.bls_max_iter, "bls_lambda0": model.bls_damping_init,
        "rtol": model.bls_rtol, "atol": model.bls_atol,
        "range_rate_physics": model.range_rate_physics,
        "count_interval_s": model.count_interval_s,
        "uplink_frequency_hz": model.uplink_frequency_hz,
        "turnaround_ratio": model.turnaround_ratio,
        "apply_light_time": model.apply_light_time,
        "apply_stellar_aberration": model.apply_stellar_aberration,
        "stellar_aberration_model": model.stellar_aberration_model,
        "ukf_alpha": model.ukf_alpha, "ukf_beta": model.ukf_beta,
        "ukf_kappa": model.ukf_kappa, "ukf_covariance_inflation": model.ukf_covariance_inflation,
        "ukf_nis_gate": model.ukf_nis_gate,
    }
    if initial is not None:  # D5b; without it the config is the same as before
        config["epoch_utc"], config["initial_orbit_moon_pa"] = initial
    options = {key: getattr(model, key) for key in (
        "arc_mode", "arc_duration_h", "arc_stride_h", "elevation_mask_deg",
        "gap_threshold_s", "ephemeris_step_s", "min_visibility_samples", "max_arcs")}
    options["measurement_seed"] = model.random_seed
    options["cold_start_seed"] = cold_start_seed_for(model.random_seed)
    options["schedule_policy"] = "planned_windows_with_real_visibility" if model.arc_mode == "prescribed" else "real_visibility_windows"
    return config, options


SUBMISSION_SCHEMA = "lunar-od-desktop-submission-v1"
SUBMISSION_FILE = "submission.json"
#: Free-text form fields → their name in a message (see ``scenario_preview.FIELD_WIDGETS``).
_TEXT_FIELD_NAMES = {"description": "Açıklama", "output_dir": "Çıktı klasörü"}
# QTextDocument.toPlainText() turns these into a space or a line feed; json.dumps only
# writes them inside string literals, where an escape keeps the same value (D5).
_PLAIN_TEXT_ESCAPES = {chr(code): f"\\u{code:04x}" for code in (0x00A0, 0x2028, 0x2029, 0xFDD0, 0xFDD1)}


def _require_utf8(form: dict) -> None:
    """Name the first form text that UTF-8 cannot write: a lone surrogate from a pasted or opened value."""
    for key, value in form.items():
        if not isinstance(value, str):
            continue
        try:
            value.encode("utf-8")
        except UnicodeEncodeError as exc:
            name = _TEXT_FIELD_NAMES.get(key, key)
            raise ValueError(f"{name} UTF-8 ile yazılamayan bir karakter içeriyor "
                             f"({exc.start + 1}. karakter: eşi olmayan vekil kod noktası).") from exc


def submission_text(model: ScenarioModel) -> str:
    """The submitted JSON of ``model``: schema, effective config, options and form (D5).

    The Senaryo page previews this text and ``prepare_desktop_job`` writes the same bytes
    (UTF-8) to ``submission.json``. The job runs ``job.json``, which ``prepare_desktop_job``
    builds from the same ``execution_payload`` and adds the run identity (id, time, output
    folder) to. Raises ``ValueError`` for an invalid form, including text UTF-8 cannot write.
    """
    config, options = execution_payload(model)
    form = asdict(model)
    _require_utf8(form)
    document = {"schema": SUBMISSION_SCHEMA, "config": config, "options": options, "form": form}
    try:
        text = json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    except ValueError as exc:
        raise ValueError("Formda JSON'a yazılamayan bir sayı var (NaN veya sonsuz).") from exc
    return text.translate(str.maketrans(_PLAIN_TEXT_ESCAPES))


def prepare_desktop_job(model: ScenarioModel, project_root: Path, *,
                        derived_from: dict | None = None) -> tuple[Path, Path, str]:
    submission = submission_text(model)
    config, options = execution_payload(model)
    origin = None
    if derived_from is not None:
        origin = json.loads(json.dumps(derived_from, ensure_ascii=False, allow_nan=False))
        if not isinstance(origin, dict) or origin.get("schema") != "lunar-od-derived-run-v1" or not isinstance(origin.get("original_form"), dict):
            raise ValueError("Kaynak koşu bilgisi geçersiz.")
        original, updated = origin["original_form"], asdict(model)
        origin["form_changes"] = [{"field": k, "before": original.get(k), "after": updated.get(k)}
            for k in sorted(original.keys() | updated.keys()) if original.get(k) != updated.get(k)]
    output = Path(model.output_dir).expanduser()
    if not output.is_absolute():
        output = Path(project_root) / output
    run_id = uuid.uuid4().hex
    folder = output.resolve() / "desktop_runs" / f"{model.name}_{run_id[:12]}"
    config["output_dir"] = str(folder)
    payload = {"schema": "lunar-od-desktop-job-v1", "run_id": run_id,
        "created_at": datetime.now(timezone.utc).isoformat(), "config": config,
        "options": options, "form": asdict(model)}
    if origin is not None:
        payload["derived_from"] = origin
    job_text = json.dumps(payload, ensure_ascii=False, indent=2)
    try:  # before the folder exists, so a job that cannot be written leaves nothing behind
        job_text.encode("utf-8")
    except UnicodeEncodeError as exc:  # the form passed submission_text; only derived_from is left
        raise ValueError("Kaynak koşu bilgisi UTF-8 ile yazılamayan bir karakter içeriyor.") from exc
    folder.mkdir(parents=True, exist_ok=False)
    path = folder / "job.json"
    path.write_text(job_text, encoding="utf-8")
    (folder / SUBMISSION_FILE).write_bytes(submission.encode("utf-8"))
    return path, folder, run_id


def runner_time_grid(duration_h: float, step_s: float) -> NDArray[np.float64]:
    """Sample times (s) of a desktop run: ``t_eval_s`` of ``run_configured_scenario``.

    ``examples/run_scenario_config.py`` is byte-preserved (REQ-SW-007) and builds this grid
    inline with the same expression. Its last sample can lie up to one step past the duration.
    """
    import numpy as np

    return np.arange(0.0, duration_h * 3600.0 + step_s, step_s)


def planned_segments(times, duration_h, stride_h):
    """Inclusive, non-overlapping sample windows; actual station mask stays intact."""
    if not all(isinstance(v, (int, float)) and math.isfinite(v) and v > 0 for v in (duration_h, stride_h)):
        raise ValueError("Planlı yay süreleri sonlu ve pozitif olmalı.")
    if duration_h > stride_h:
        raise ValueError("Planlı yay süresi yay adımından uzun olamaz.")
    span, stride = duration_h * 3600, stride_h * 3600
    starts, ends = [], []
    import bisect
    origin = 0.0
    if len(times) == 0:
        return starts, ends
    if times[-1] / stride > 250000:
        raise ValueError("Planlı pencere sayısı 250.000 sınırını aşıyor.")
    while origin + span <= times[-1] + 1e-9:
        lo = bisect.bisect_left(times, origin)
        hi = bisect.bisect_right(times, origin + span) - 1
        if hi >= lo:
            # Adjacent closed windows share an endpoint: keep it only once.
            if ends and lo <= ends[-1]:
                lo = ends[-1] + 1
            if hi >= lo:
                starts.append(lo)
                ends.append(hi)
        origin += stride
    return starts, ends
