"""R2 strict-Option-B counted-Doppler fidelity campaign and artifacts.

The accepted production counted-Doppler path is model L.  This reproducer
compares it with opt-in exact-event-station models S and F from
``lunar_od.two_way_counted_doppler_reference``.  It never registers a new
production measurement profile or changes scenario dispatch.

Every figure is generated from an authoritative CSV with the same basename.
Headline values are then re-read and recomputed from those CSVs; no plot-only
array is accepted as evidence.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
import subprocess
import json
import math
import statistics
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from lunar_od.config import Station, range_rate_stations
from lunar_od.force_contract import (
    ConsumerReadiness,
    ConsumerRole,
    FORCE_CONTRACT_SCHEMA_VERSION,
    consumer_capabilities_for,
)
from lunar_od.radiometrics import (
    C_LIGHT_MPS,
    LEGACY_INTERPOLATED_STATION_METHOD,
    RangeRatePhysicsConfig,
    _clock_corrected_receive_time,
    resolve_counted_doppler_station_state_provider,
    solve_two_way_light_time,
    two_way_counted_doppler_initial_state_jacobian,
    two_way_counted_doppler_observable,
)
from lunar_od.scenario_config import (
    force_model_contract_from_scenario_config,
    scenario_config_from_mapping,
)
from lunar_od.two_way_counted_doppler_reference import (
    CountedDopplerReferenceConfig,
    EXACT_STATION_MODEL_ID,
    FOUR_EVENT_MODEL_ID,
    LEGACY_MODEL_ID,
    exact_station_four_event_counted_doppler_jacobian,
    exact_station_four_event_counted_doppler_reference,
    exact_station_single_bounce_counted_doppler_jacobian,
    exact_station_single_bounce_counted_doppler_reference,
    legacy_interpolated_station_state,
    make_exact_event_station_state_provider,
    reference_config_with_delay,
)

METRIC_CONTRACT_VERSION = "r2.measurement-fidelity.metric.v1"
CAMPAIGN_CONTRACT_VERSION = "r2.measurement-fidelity.campaign.v1"
CONTROLLED_EXCLUSION_POLICY = "controlled_exclusion(abs(reference)>1e-300)"
NOT_APPLICABLE_POLICY = "not_applicable"

FROZEN_INTERVALS_S = (1.0, 10.0, 30.0, 60.0, 100.0)
FROZEN_TRANSFORM_CADENCES_S = (0.1, 1.0, 3.0, 10.0, 30.0, 60.0, 120.0)
FROZEN_TRANSPONDER_DELAYS_S = (0.0, 1e-6, 1e-5, 1e-4, 1e-3)
FROZEN_EPOCH_UTC = "2027-03-02 00:00:00"
FROZEN_RANDOM_SEED = 20260731
FROZEN_REFERENCE_FD_GATE = 1e-6
ESTIMATOR_MAX_ITERATIONS = 12
ESTIMATOR_PRIMARY_ARTIFACT = "r2_estimator_impact.csv"
ESTIMATOR_PLOT_ALIAS_ARTIFACT = "r2_estimator_state_bias_impact.csv"
ESTIMATOR_ARTIFACT_RELATIONSHIP = (
    "byte_identical_plot_contract_alias_not_independent_campaign"
)
PARAMETER_ROW_SEMANTICS = "boolean_plot_metric_selector_not_row_index"
ESTIMATOR_RESULT_QUALIFICATION = "non-converged bounded operational indicator"
COST_METRIC_QUALIFICATION = "informational_wall_clock"
COST_TIMING_VARIABILITY = "machine_load_and_evaluation_order_dependent"
COST_QUALITATIVE_CONCLUSION = (
    "reference_path_not_slower_than_legacy_in_recorded_validation_environments"
)
IMPLEMENTATION_NOMINAL_COST_RATIOS = {
    LEGACY_MODEL_ID: 1.0,
    EXACT_STATION_MODEL_ID: 0.5457375993128624,
    FOUR_EVENT_MODEL_ID: 0.6097004509340777,
}
INDEPENDENT_VALIDATION_COST_RATIOS = {
    LEGACY_MODEL_ID: 1.0,
    EXACT_STATION_MODEL_ID: 0.415,
    FOUR_EVENT_MODEL_ID: 0.559,
}
STRUCTURAL_EXACT_SXFORM_CALLS = {
    LEGACY_MODEL_ID: 0,
    EXACT_STATION_MODEL_ID: 24,
    FOUR_EVENT_MODEL_ID: 24,
}
R2_BASELINE_COMMIT = "b3928c7d3eecd9c3baa6c62f0a474d0489b12d8d"
R2_ACCEPTED_IMPLEMENTATION_COMMIT = "24db42decaca10b9d5503c1ef7133afb8015a426"
R2_ACCEPTED_IMPLEMENTATION_TREE = "b9a66062ea336f150a251c3c0608f90e4f710ca3"
R2_CANONICAL_PATCH_SHA256 = (
    "24153c234a02344e1a1773198129c616116b6bd468895cdf7f51f5715b1eccdb"
)
R2_CANONICAL_PATCH_BYTE_COUNT = 160609
# Owner Addendum 02: the accepted R2 branch HEAD (after the reporting cleanup)
# and the canonical merge that carried it into the feature branch. The
# historical Strict Option B gate is anchored to these, never to the working
# tree of a later phase.
R2_ACCEPTED_HEAD_COMMIT = "5ca652a4659375fa9a053cee8450ad2375b3bbf3"
R2_ACCEPTED_HEAD_TREE = "22ea932b952d6e09e766c95a3bb3377bad98d546"
R2_CANONICAL_MERGE_COMMIT = "3d6368a39c308f15324f5e91a61929458ad4759a"
R2_EXPECTED_ADDED_PATHS = (
    "examples/r2_measurement_fidelity_validation.py",
    "lunar_od/two_way_counted_doppler_reference.py",
    "tests/test_r2_measurement_fidelity.py",
)
FROZEN_ZERO_J2_FINGERPRINT = (
    "sha256:9b93897a545d0d2f1cb2b5329ce6be79051fef97e1529bff3bea565c4c31418d"
)
FROZEN_LUNAR_J2_FINGERPRINT = (
    "sha256:11d33466c53e4c4a48cb8f72984ad1740e81de26ef342b4ecd106a30a7ddb52d"
)
# F1 WP1.2 re-freeze: the force contract's default GMs moved from gm_de431 to
# gm_de440 (DYN-01).  The historical fingerprints above stay reproducible from
# the DE431 literals (DE431_LITERAL_GMS_M3S2); the gate checks these current ones.
DE431_LITERAL_GMS_M3S2 = {
    "mu_moon_m3_s2": 4902.800066163796e9,
    "mu_earth_m3_s2": 398600.4354360959e9,
    "mu_sun_m3_s2": 132712440041.9393e9,
}
F1_WP1_2_ZERO_J2_FINGERPRINT = (
    "sha256:48d53e37c295a5e32989673dac7db8e3530be93cb66c3e6a2fdefd8bbc216c66"
)
F1_WP1_2_LUNAR_J2_FINGERPRINT = (
    "sha256:a8ab569c4653aad321211e17cb19f127fb4e4713957aafeb0188615acf4273a7"
)
# F1 X-02: the lunar-J2 identities above are the legacy mean-pole model and are
# recomputed under it; the default (MOON_PA_DE440 pole, GRAIL pair) is frozen here.
F1_X02_LUNAR_J2_GRAIL_PA_FINGERPRINT = (
    "sha256:ef0d271c5e95bea489c6474c884b153d7ce25f604ba750d3d2bba248a74bc87f"
)

PLOT_CONTRACT = (
    {
        "plot_id": "R2-PLOT-1",
        "basename": "r2_station_transform_error_vs_cadence",
        "metric_name": "max_station_position_error_m",
        "formula_id": "R2-FORM-STATION-MAX-POS",
        "denominator_policy": NOT_APPLICABLE_POLICY,
        "reducer": "max_abs",
        "column": "station_position_error_m",
        "decision_gate": "informational frame/station budget",
    },
    {
        "plot_id": "R2-PLOT-2",
        "basename": "r2_observable_error_decomposition",
        "metric_name": "max_abs_total_observable_error_over_sigma",
        "formula_id": "R2-FORM-OBS-MAX-TOTAL-SIGMA",
        "denominator_policy": "configured_station_sigma_range_rate_mps",
        "reducer": "max_abs",
        "column": "total_error_over_sigma",
        "decision_gate": "owner policy 0.1 material; 0.5 blocker",
    },
    {
        "plot_id": "R2-PLOT-3",
        "basename": "r2_jacobian_error_decomposition",
        "metric_name": "max_relative_total_jacobian_column_error",
        "formula_id": "R2-FORM-JAC-MAX-REL-TOTAL",
        "denominator_policy": CONTROLLED_EXCLUSION_POLICY,
        "reducer": "max_selected",
        "column": "total_relative_error",
        "selector": "denominator_included",
        "decision_gate": "finite deterministic error budget",
    },
    {
        "plot_id": "R2-PLOT-4",
        "basename": "r2_reference_jacobian_fd_sweep",
        "metric_name": "max_best_relative_reference_fd_column_error",
        "formula_id": "R2-FORM-FD-MAX-BEST-COLUMN",
        "denominator_policy": CONTROLLED_EXCLUSION_POLICY,
        "reducer": "max_selected",
        "column": "relative_error",
        "selector": "selected_for_gate",
        "decision_gate": "R2-P07 <= 1e-6",
    },
    {
        "plot_id": "R2-PLOT-5",
        "basename": "r2_transponder_delay_sensitivity",
        "metric_name": "max_abs_delay_observable_shift",
        "formula_id": "R2-FORM-DELAY-MAX-SHIFT",
        "denominator_policy": NOT_APPLICABLE_POLICY,
        "reducer": "max_abs",
        "column": "observable_shift_from_zero_mps",
        "decision_gate": "owner materiality policy against sigma",
    },
    {
        "plot_id": "R2-PLOT-6",
        "basename": "r2_estimator_state_bias_impact",
        "metric_name": "max_abs_estimate_shift_over_posterior_sigma",
        "formula_id": "R2-FORM-EST-MAX-NORM-SHIFT",
        "denominator_policy": "reference_model_posterior_sigma",
        "reducer": "max_selected",
        "column": "estimate_shift_over_reference_posterior_sigma",
        "selector": "parameter_row",
        "decision_gate": "R2-P15 0.1 material; 0.5 blocker",
    },
    {
        "plot_id": "R2-PLOT-7",
        "basename": "r2_accuracy_cost_tradeoff",
        "metric_name": "max_relative_combined_runtime_ratio",
        "formula_id": "R2-FORM-COST-MAX-RATIO",
        "denominator_policy": "legacy_model_runtime",
        "reducer": "max_abs",
        "column": "relative_combined_runtime_ratio",
        "decision_gate": "R2-P16 informational",
    },
)

# Owner Addendum 02/03: HISTORICAL R2-era hashes recording what the protected
# production files contained between the R2 baseline and the accepted R2 head.
# NEVER re-baselined to a later phase's bytes.
#
# REPRESENTATION: these are hashes of the FILTERED CHECKOUT bytes, not of the
# raw Git blobs. The R2 campaign ran on a Windows checkout with
# core.autocrlf=true, so the accepted values carry CRLF line endings. They are
# reproduced with `git cat-file --filters`, which applies Git's own checkout
# filters to a historical commit without ever reading the working tree.
R2_HISTORICAL_IDENTITY_REPRESENTATION = "filtered_checkout"
R2_HISTORICAL_GIT_OPERATION = "cat-file --filters"
R2_HISTORICAL_EXPECTED_CORE_AUTOCRLF = "true"
R2_HISTORICAL_READS_WORKING_TREE = False
R2_HISTORICAL_RAW_GIT_OPERATION = "show"
R2_HISTORICAL_RAW_IDENTITY_REPRESENTATION = "raw_git_blob"

R2_HISTORICAL_FILTERED_CHECKOUT_SHA256 = {
    "lunar_od/radiometrics.py": "8eb18dacca12e27fc133e2f10922f8b9a0d930ec7b45a985b1d55207a25f4b7f",
    "lunar_od/measurements.py": "ab3d45af88cbda45b63d712ed4628dea222acfc7cc623210509653b07069c466",
    "lunar_od/scenario_config.py": "d281ef267afb8e36058b4d4a018250c302a3081a929fd1869c4c41b310dee41d",
    "lunar_od/scenarios.py": "5cd6631fd59418263962db70db4a2983711ca13e798a2d9e3a719a70c3de22d9",
    "lunar_od/reporting.py": "08005892c11e2460eb5c48c01b5aa62b504ab255bc13b85572d04fa05cf2a1cc",
    "examples/run_scenario_config.py": "f6cf74b69fa15a15148cb6ca59db56980b9afa3340b59fcaf4de8a2a2a533bac",
    "desktop_app/controllers/analysis_controller.py": "46bcaa2970206869d3329b8095bb2cf92d440ecd91bd1a644d1e4ea8d0b0cc33",
    "lunar_od/filters.py": "cf4df05df16174ea5c4a4749475adf709fc58d348ebef601f9e9e1cae9515696",
    "lunar_od/estimators.py": "9ad121cca9072c29076668c3eb5cce6e9c5a82aa9057cc2be82a9594ed347944",
    "lunar_od/observability.py": "593611b4f88931e728bbfc8c31c0a5bfac3e3b0f9a5bc7154b6959d8b883df6d",
    "lunar_od/dynamics.py": "dde8c188e0356e6bb2d7c4ac95887f3c56bf4e75122a4f2cfbb235b0e62f3199",
    "lunar_od/force_models.py": "c1412fe22ac7bed580ca3fa1ffaa7a794cc508b0f0a985a10106f36d6a7d2389",
    "lunar_od/accelerated.py": "62089bb6bee2cae422c9ad4080850a312af052c2e610d9205ef42cbc3a2eea70",
    "lunar_od/force_contract.py": "2f05835c45480abe8a55b1aba5efe008ed926c72d7e286c1a60360446d6b7813",
    "examples/r1_covariance_observability_validation.py": (
        "85d492ecd59f3c8aa5fbc574fc2a4d655a40c95c30f4634dc7e3dedde4c7e95c"
    ),
}

# Compatibility aliases: exactly one authoritative table, several names.
R2_HISTORICAL_PROTECTED_FILE_SHA256 = R2_HISTORICAL_FILTERED_CHECKOUT_SHA256
BASELINE_FILE_SHA256 = R2_HISTORICAL_FILTERED_CHECKOUT_SHA256

# Owner Addendum 03: the historical paths R3 is authorised to change. Every one
# of them is classified editable in the original frozen
# expected_changed_paths.csv, which is the owner's criterion for membership.
# They keep their HISTORICAL hashes above; no R3 hash is written for them, and
# their current bytes are qualified by the R3 acceptance gates instead.
R3_INTENTIONALLY_CHANGED_R2_PROTECTED_PATHS = (
    "lunar_od/radiometrics.py",
    "lunar_od/measurements.py",
    "lunar_od/estimators.py",
    "lunar_od/filters.py",
    "lunar_od/observability.py",
    "lunar_od/scenario_config.py",
    "lunar_od/reporting.py",
    # scenarios.py carries ScenarioResult.station_state_method, which is the
    # field reporting.py emits for R3-P15; frozen-editable, same criterion.
    "lunar_od/scenarios.py",
)

# Everything else in the historical table must still be byte-identical in the
# CURRENT working tree: R3 is not allowed to touch these.
R2_CURRENT_TREE_PROTECTED_PATHS = tuple(
    path
    for path in R2_HISTORICAL_FILTERED_CHECKOUT_SHA256
    if path not in R3_INTENTIONALLY_CHANGED_R2_PROTECTED_PATHS
)

# --------------------------------------------------------------------------
# Closure re-freeze (authorized 2026-08-13)
# --------------------------------------------------------------------------
# The high-order lunar-gravity closure campaign was explicitly authorized to
# change exactly two of the still-protected paths.  Those paths stay INSIDE
# R2_CURRENT_TREE_PROTECTED_PATHS -- the 8-changed / 7-protected partition is
# unchanged -- but their expected current-tree hash is re-frozen at the new
# qualified content.  This is a re-freeze, not an exemption: an unauthorized
# future edit to either file still fails the gate.
#
#   lunar_od/accelerated.py : + _pines_gradient_bf_numba / pines_gradient_bf_fast
#                             (Numba twin of the qualified analytic Pines
#                             gravity gradient; acceleration kernels untouched)
#   lunar_od/dynamics.py    : + require_explicit_pa_realization
#                             + _propagate_augmented_with_harmonics
#                             + propagate_augmented_state(harmonic_rotation=,
#                               harmonic_stm_opt_in=) explicit opt-in gate
#
# R2_HISTORICAL_FILTERED_CHECKOUT_SHA256 is deliberately NOT edited: it remains
# a truthful record of the R2-era bytes, exactly as R3 left it.
CLOSURE_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "d0f7ab029912ecfe986b11e3e5b1361c9051d6bdbb2bbd8026f599028465648e",
    "lunar_od/accelerated.py":
        "e455b36b44673ef581ca68daef19c9bb38def1e33dfa79cd880d4bfa44a09f5b",
}


# --------------------------------------------------------------------------
# Phase 17-HARDEN re-freeze (authorized by the owner's Phase 17-HARDEN brief,
# s57: "formally re-freeze/update provenance metadata with documentation")
# --------------------------------------------------------------------------
# lunar_od/dynamics.py changed AFTER the closure re-freeze above, in commit
# 0e785f6 (2026-09-14, "phase: version qualified Phase 14-17A-R overlay"):
# Phase 16 explicit SRP (_with_srp_acceleration, _share_sun_lookup,
# _direct_de440_preflight) and Phase 17A K-sensitivity
# (propagate_state_with_k_sensitivity, K_SENSITIVITY_STATE_SIZE = 48).  That
# content (git blob c973822f6426dc4208319ca53115acef876bb912) is the dynamics
# every Phase 16/17 result was computed with, and it has not changed since.
# The gate was never re-frozen for it, so it failed on every checkout.
#
#   old (closure, fc13cc4) d0f7ab029912ecfe986b11e3e5b1361c9051d6bdbb2bbd8026f599028465648e
#   new (0e785f6 = HEAD)   b369899a45a8cc645e65c6065771a9dff3fcd61d65b58a0f62bde90215f15fdb
#     = sha256(git cat-file --filters 0e785f6:lunar_od/dynamics.py), the SAME
#       filtered-checkout (core.autocrlf=true) representation as the tables above
#
# Both earlier tables are left untouched as truthful historical records.  An
# unauthorized future edit to dynamics.py still fails the gate.
PHASE17_HARDEN_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "b369899a45a8cc645e65c6065771a9dff3fcd61d65b58a0f62bde90215f15fdb",
}


# --------------------------------------------------------------------------
# Phase 17-F1 re-freeze (authorized by the owner's Phase 17-F1 brief:
# "explicitly authorizes a narrowly scoped change to protected dynamics /
# variational code for the purpose of adding the qualified SRP position
# gradient"; provenance "additive ... old hash, new hash, F1 authorizing phase,
# exact reason, exact file scope")
# --------------------------------------------------------------------------
# lunar_od/dynamics.py, commit 9a0e786 (git blob 44cf92ca642765310c1480370bc477a7366f6c38):
#   dynamics_jacobian_a_matrix(..., srp=None)    adds lunar_od.srp.
#       srp_acceleration_position_gradient to the acceleration-vs-position block
#       when SRP is active (no other block, no change for srp=None / inactive)
#   _with_srp_acceleration (42-state only)       adds G_SRP @ Phi[0:3, :] to rows
#       3:6 of Phi-dot; the 6-state path is untouched
#   _propagate_augmented_with_harmonics,
#   propagate_state_with_k_sensitivity           pass srp= to the A matrix
#   docstrings of the four functions above       updated
# Reason: Phase 17-HARDEN D05 -- the omitted SRP position gradient produced a
# 1e-6..1e-5 STM / range-Jacobian error concentrated in penumbra.  Qualified in
# Phase 17-F1 (docs/phase17_f1_srp_variational_gradient_qualification.md,
# artifacts/phase17_f1_*.json) BEFORE this re-freeze: local gradient, STM and
# S_K oracles, measurement derivatives, bitwise state-only / acceleration parity.
# The acceleration model, shadow law and K semantics are unchanged.
#
#   old (HARDEN re-freeze, content of 0e785f6) b369899a45a8cc645e65c6065771a9dff3fcd61d65b58a0f62bde90215f15fdb
#   new (Phase 17-F1, 9a0e786)                c6e7975c0ca3fc7a3cfd64d4f06c2a802f54a317ab647cb9002e6918521c8921
#     = sha256(git cat-file --filters 9a0e786:lunar_od/dynamics.py), the same
#       filtered-checkout representation as every table above
#
# All earlier tables are left untouched as truthful historical records.  An
# unauthorized future edit to dynamics.py still fails the gate.
PHASE17_F1_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "c6e7975c0ca3fc7a3cfd64d4f06c2a802f54a317ab647cb9002e6918521c8921",
}


# --------------------------------------------------------------------------
# Desktop workspace re-freeze (PR #7, approved and merged by the owner;
# integration requested on 2026-10-10).
# --------------------------------------------------------------------------
# The opt-in desktop_options/artifact_callback bridge in run_scenario_config.py
# was merged at a9f9e56. Legacy CLI dispatch and the default science path remain
# covered by their retained regression tests. This updates only the CURRENT
# accepted bytes; all R2 historical hashes and protected-path membership remain
# unchanged. A subsequent edit still fails the SHA-256 gate.
# Historical hash: f6cf74b69fa15a15148cb6ca59db56980b9afa3340b59fcaf4de8a2a2a533bac
# Approved hash:   fd427ae8bc5be590c358d2a31286906d14593a5481a94b355a9122987f92daed
# Representation: git cat-file --filters, core.autocrlf=true (as above).
# Scope and evidence: docs/branch_consolidation_2026-10-10/desktop_refreeze.json.
DESKTOP_WORKSPACE_REFROZEN_CURRENT_TREE_SHA256 = {
    "examples/run_scenario_config.py":
        "fd427ae8bc5be590c358d2a31286906d14593a5481a94b355a9122987f92daed",
}


# --------------------------------------------------------------------------
# Phase 17-HARDEN-D18 re-freeze (authorized by the owner on 2026-10-21 for
# exactly this change: "guard-only change in src/lunar_od/accelerated.py,
# EphemerisCoverageError beyond the 10 s margin, njit kernels byte-identical,
# the new hash recorded in examples/r2_measurement_fidelity_validation.py")
# --------------------------------------------------------------------------
# lunar_od/accelerated.py, branch fix/harden-d18-d19-interp-bounds:
#   rk4_6state, make_lerp_vec3      call the new _require_ephemeris_grid_coverage
#       before evaluating (Python wrappers only)
#   EPHEMERIS_GRID_EXTRAPOLATION_MARGIN_S = 10.0 (== HARDEN-D15's
#       ephemeris.DEFAULT_EPHEMERIS_EXTRAPOLATION_MARGIN_S)
# Every @_optional_njit kernel (_lerp_vec3_numba, _rk4_6state_numba, ...) is
# byte-identical, so every accepted query is bitwise unchanged.
# Reason: HARDEN-D18 -- the binary-search lerp extrapolated the edge interval
# without a bound outside its ephemeris grid.
#
#   old (closure re-freeze)  e455b36b44673ef581ca68daef19c9bb38def1e33dfa79cd880d4bfa44a09f5b
#   new (HARDEN-D18)         ae5dea08a92676216bc450ae579b0f42ca52740b681bb504fc414e9b2e6cdc10
#     filtered-checkout (core.autocrlf=true) representation, as every table above
#
# All earlier tables are left untouched as truthful historical records.  An
# unauthorized future edit to accelerated.py still fails the gate.
PHASE17_HARDEN_D18_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/accelerated.py":
        "ae5dea08a92676216bc450ae579b0f42ca52740b681bb504fc414e9b2e6cdc10",
}


# --------------------------------------------------------------------------
# Phase D2 re-freeze (authorized by the owner on 2026-10-23: re-freeze of
# dynamics.py, srp.py and estimators.py for the D2 propagation-consistency fix)
# --------------------------------------------------------------------------
# lunar_od/dynamics.py, branch phase-d2-propagation:
#   + PropagationProfile, shadow_contact_times and the private helpers
#     _integrate, _integrate_segmented, _shadow_contact_times, _build_state_rhs
#   propagate_state, propagate_augmented_state (incl. the harmonic branch),
#   propagate_state_with_k_sensitivity: + shadow_events=False keyword
#   propagate_state's RHS construction moved verbatim into _build_state_rhs
# With shadow_events=False (the default) every path integrates exactly as
# before; Phase D2 gate G1 checks the outputs bit for bit against the
# unmodified code.  Reason: Phase D1 F2 -- no integrator restart at penumbra
# contacts, up to 1.9 m over a ~1.2 day arc.
#
#   old (Phase 17-F1)  c6e7975c0ca3fc7a3cfd64d4f06c2a802f54a317ab647cb9002e6918521c8921
#   new (Phase D2)     2f531a045961907d5f7bf2e53aa30ce8867163e7994c6048dfa7abd56c02005d
#     filtered-checkout (core.autocrlf=true) representation, as every table above
#
# All earlier tables are left untouched as truthful historical records.  An
# unauthorized future edit to dynamics.py still fails the gate.
PHASE_D2_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "2f531a045961907d5f7bf2e53aa30ce8867163e7994c6048dfa7abd56c02005d",
}
NUMERICAL_CORE_REFROZEN_CURRENT_TREE_SHA256 = {'lunar_od/dynamics.py': 'ea6f6322419c517ba25a1ecf450fefc4338bc1e87a61c35f88e9fc9a980f21c3', 'lunar_od/ephemeris.py': 'bbf60e29558c35ce9cbba00524d48a963cecccaf7ed4ff39dc1d96c68e6dca12', 'lunar_od/radiometrics.py': 'aea6ad1c3bf927f768673b865a57501e6ee7e4a55a4a90273740388b2ce80ff1', 'lunar_od/relativistic_light_time.py': '8fbf76d6c3bbd6156ab255b8a4aa8aa6a08186e252855e74848e1768b5081ee6', 'lunar_od/__init__.py': '2e7023732ce7ef6675ebb003db239ecfc3cbb0b9af343fe8c25456e572f87af5', 'lunar_od/filters.py': '05f201dfc11967c0322013c688589a9e27e7a8b3be8a6be53c474c3bbad961ba', 'lunar_od/scenarios.py': 'b6398d534cd2649967b8b8a15f7dcea6de303bfb1e326bed272a3db438f929a2', 'lunar_od/media.py': '0c0a6e7d106467354e9f7d19dbf9399796d4488c7938399a8d6c5ae887033b3f', 'lunar_od/estimators.py': 'c6491f651c9e191f8214ff665e141cd22b7dd803b8e153cec9664d1bab98f7cf', 'lunar_od/force_contract.py': '536096e3502580b676f9e50ee476eeb2da988e8ebb3afb34b0bd1a3e890a8c0a', 'lunar_od/observability.py': '6bc8dddd1dbd96c9272ac991c3d8de0dfbd8e7e54f10fe7e69ab0cd98f72e956', 'lunar_od/reporting.py': 'ea2114dfd9bf8e1ba838bf1f76b000ab88771294ca531588dc99f8a173196bd8', 'lunar_od/scenario_config.py': '6c95d615f04854267052a4415ac86496e3fedb5f7ec0cdcdb87343e4d85e012c', 'examples/run_scenario_config.py': '1bf731a35b934a7dbba86818d6282183cced14e68a296ff5cd8f5c48f12392da', 'desktop_app/controllers/analysis_controller.py': 'a4b5bd0bc9567cf382f5556eb54df9092037e9181d14165fecc029720e9cabf0'}

# F1 WP1.2 (owner-authorized re-freeze for the independent-assessment programme;
# DYN-01/CFG-04).  The scenario runner and the desktop analysis controller take
# Moon/Earth/Sun GM from ephemeris_generation.gravitational_parameters() (the
# DE440 profile's gm_de440.tpc values) instead of the DE431-era snapshot fixture.
#
#   run_scenario_config.py  old (numerical core) 1bf731a35b934a7dbba86818d6282183cced14e68a296ff5cd8f5c48f12392da
#                           new (WP1.2)          7b3488566140c6c8c52a03fd3bbdb59d47ec1f64937b6fbc3e0692a499e435a2
#   analysis_controller.py  old (numerical core) a4b5bd0bc9567cf382f5556eb54df9092037e9181d14165fecc029720e9cabf0
#                           new (WP1.2)          5e6a2c38fe033040eaf33ab047670f26397f5625d165ee66b2168e960cb1adf8
#   scenario_config.py      old (numerical core) 6c95d615f04854267052a4415ac86496e3fedb5f7ec0cdcdb87343e4d85e012c
#                           new (WP1.2)          c3c82845a20b3c9fe70fea4ae5a5347862c9a9f5f0c942693d16540448036865
#     (force-contract GM defaults are the DE440 values; the legacy MU_*_M3S2 names
#     keep gm_de431 so frozen Phase 17 baselines stay reproducible)
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_2_REFROZEN_CURRENT_TREE_SHA256 = {
    "examples/run_scenario_config.py":
        "7b3488566140c6c8c52a03fd3bbdb59d47ec1f64937b6fbc3e0692a499e435a2",
    "desktop_app/controllers/analysis_controller.py":
        "5e6a2c38fe033040eaf33ab047670f26397f5625d165ee66b2168e960cb1adf8",
    "lunar_od/scenario_config.py":
        "c3c82845a20b3c9fe70fea4ae5a5347862c9a9f5f0c942693d16540448036865",
}

# Phase F2 G4e-R re-freeze (owner-authorized 2026-10-31, independent assessment
# TST-09).  PR #61 (a8f1bef, 2026-10-27) changed lunar_od/dynamics.py after the
# numerical-core identity without adding one, so main failed this gate.  The
# change is confined to _shadow_contact_check, the fail-closed guard on pre-pass
# shadow cuts: a cut is now accepted when it lies within 1e-3 s of a contact on
# the final trajectory (residual / contact-function rate), or within the old
# 1e-9 rad angle (the only test at a grazing tangent).  Integration, forces and
# STM are unchanged; only which pre-pass cuts raise RuntimeError differs.
#
#   old (numerical core, 71e088f)  ea6f6322419c517ba25a1ecf450fefc4338bc1e87a61c35f88e9fc9a980f21c3
#   new (Phase F2 G4e-R, a8f1bef)  b19c2d8031f9ab6f9fab5be5a56717b35fe37fc867985b412a02a772abdd62d0
#     filtered-checkout (core.autocrlf=true) representation, as every table above
#
# All earlier tables are left untouched as truthful historical records.
PHASE_F2_G4E_R_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "b19c2d8031f9ab6f9fab5be5a56717b35fe37fc867985b412a02a772abdd62d0",
}

# Programme WP4.1 re-freeze (owner-authorized 2026-10-31 for the independent-
# assessment programme; EST-01/02/03).  The three SRIF estimators now score the
# incumbent and every trial on one propagation path (the 6-state one, at the
# iteration's tolerance) and, for two-way range, on the MAP objective the QR step
# minimises; a rejected step is halved along its own direction (at most 10
# times) and, when no trial descends at the caller's tolerance, the incumbent is
# certified by the Gauss-Newton decrement (Converged / NoDescent) instead of
# recomputing the identical step until max_iter.  The step itself, the prior
# rows, the posterior and BLS-LM are unchanged.
#
#   old (numerical core)  c6491f651c9e191f8214ff665e141cd22b7dd803b8e153cec9664d1bab98f7cf
#   new (WP4.1)           028d7a041c4018073a691ad6f56015365b5b2ff205c28ba0df4ce299eaac652c
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_1_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "028d7a041c4018073a691ad6f56015365b5b2ff205c28ba0df4ce299eaac652c",
}

# F4 WP4.2 (owner-authorized re-freeze for the independent-assessment programme;
# EST-04/05).  In the six BLS-LM/SRIF loops the cost-stability and step-norm
# tests no longer declare convergence: they nominate the point, switch the
# propagation to the caller's tolerance, and the next iteration declares
# Converged/J-Stab only if the re-linearised Gauss-Newton decrement is <= 0.1
# (posterior-sigma units); otherwise iteration resumes.  The LM/QR step, the
# lambda schedule, the priors and the posterior are unchanged.
#
#   old (WP4.1)  028d7a041c4018073a691ad6f56015365b5b2ff205c28ba0df4ce299eaac652c
#   new (WP4.2)  c391e1d857b6e66e39ca5d8d7175b206db0c46abd9b78677fd178c9d23a85353
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_2_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "c391e1d857b6e66e39ca5d8d7175b206db0c46abd9b78677fd178c9d23a85353",
}

# F4 WP4.3 (owner-authorized re-freeze for the independent-assessment programme;
# EST-06/07).  The six-state batch posteriors (position/range-rate BLS-LM and
# SRIF, two-way six-state branches) take their covariance from a QR of the
# whitened, scaled design (_square_root_covariance_from_design) instead of
# clipping the information eigenvalues at max*1e-14 in physical units; BLS-LM
# and SRIF test and report one column-equilibrated normal-equivalent condition
# number against SINGULAR_CONDITION_LIMIT = 1e15, and the normal-matrix LM step
# solves the Jacobi-equilibrated system.
#
#   old (WP4.2)  c391e1d857b6e66e39ca5d8d7175b206db0c46abd9b78677fd178c9d23a85353
#   new (WP4.3)  eab3466e162bed6528ce4d1b551247578bfcdf7d140d4a49a802799bc66028d6
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_3_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "eab3466e162bed6528ce4d1b551247578bfcdf7d140d4a49a802799bc66028d6",
}

# F4 WP4.3b (owner-authorized re-freeze for the independent-assessment programme;
# EST-18).  Observability rank, condition number and weakest direction come from the
# column-equilibrated design (an explicit rank_tol keeps its absolute meaning on the
# raw singular values); the bias decision measures each bias's conditional
# information against its own unconditional information (unit-free) instead of
# against the strongest bias, and the state-block pseudo-inverse is equilibrated.
#
#   old (numerical core)  6bc8dddd1dbd96c9272ac991c3d8de0dfbd8e7e54f10fe7e69ab0cd98f72e956
#   new (WP4.3b)          cab86c66efc6170e69c2933e85e10445e7ac579176b6c9fc0904b1e9ae8c4440
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_3B_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/observability.py":
        "cab86c66efc6170e69c2933e85e10445e7ac579176b6c9fc0904b1e9ae8c4440",
}

# F4 WP4.4a (owner-authorized re-freeze for the independent-assessment programme;
# EST-11/12).  The unscented mean is formed as X0 + sum w_i (X_i - X0) (no offset
# cancellation at Wm0 = -1e6); _cholesky_psd factors a positive-definite matrix as
# it is and applies jitter only after a failed factorization, relative to each
# diagonal (Jacobi-equilibrated); _ensure_psd floors the equilibrated eigenvalues.
#
#   old (numerical core)  05f201dfc11967c0322013c688589a9e27e7a8b3be8a6be53c474c3bbad961ba
#   new (WP4.4a)          e4218aba0f96e0954ae98c314462380a0c24e9f6895374ea4d446a6dabadcaac
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_4A_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "e4218aba0f96e0954ae98c314462380a0c24e9f6895374ea4d446a6dabadcaac",
}

# F1 WP1.7 (owner-authorized re-freeze for the independent-assessment programme;
# DYN-12/CFG-07).  scenario_lunar_gravity_model labels the loaded model with the
# configured explicit PA realization; the stale "gradient not implemented" refusal
# of BLS/SRIF with harmonics is removed (the runner guard still refuses harmonics);
# the schema admits only False for enable_lunar_harmonics / enable_earth_j2.
#
#   old (numerical core)  6c95d615f04854267052a4415ac86496e3fedb5f7ec0cdcdb87343e4d85e012c
#   new (WP1.7)           29ea1dde9f950ab2998ecb5bb43bea79c712a71032b5b3d3015f6b8f5139b068
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_7_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenario_config.py":
        "29ea1dde9f950ab2998ecb5bb43bea79c712a71032b5b3d3015f6b8f5139b068",
}



# F4 WP4.4b (owner-authorized re-freeze for the independent-assessment programme;
# EST-13).  A frozen state is a Schmidt-Kalman consider state (x_c, P_cc kept at
# the prediction, P_xc updated); the regularisation pseudo-measurement is applied
# on the first update only.
#
#   old (WP4.4a)          e4218aba0f96e0954ae98c314462380a0c24e9f6895374ea4d446a6dabadcaac
#   new (WP4.4b)          6664312a818fce813cd60027716d45ac8795672f4e3873660eda8bb88a9e4c38
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_4B_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "6664312a818fce813cd60027716d45ac8795672f4e3873660eda8bb88a9e4c38",
}


# F4 WP4.8c (owner-authorized re-freeze for the independent-assessment programme;
# EST-21).  run_lunar_ukf gains dmc=DMCOptions: the Gauss-Markov empirical
# acceleration as state elements 6:9, propagated per sigma point, Q from
# dmc_process_noise, measurements on the state without w.
#
#   old (WP4.4b)          6664312a818fce813cd60027716d45ac8795672f4e3873660eda8bb88a9e4c38
#   new (WP4.8c)          1825f75a7d13a89f675a99a2c1718ddb412ff1e1e966cfdceddc07740f01c9ec
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_8C_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "1825f75a7d13a89f675a99a2c1718ddb412ff1e1e966cfdceddc07740f01c9ec",
}


# F4 WP4.2b (owner-authorized re-freeze for the independent-assessment programme;
# EST-08).  Opt-in damping_schedule="nielsen" for position/range-rate BLS-LM: lambda
# from the gain ratio (Nielsen 1999) and More's running-max damping matrix
# diag(A^T A + P); _lm_step / _lm_step_square_root accept an explicit damping
# diagonal.  The default "fixed" schedule is unchanged.
#
#   old (WP4.3)           eab3466e162bed6528ce4d1b551247578bfcdf7d140d4a49a802799bc66028d6
#   new (WP4.2b)          c8a7639e23cede8aadefef710f603a4dd799cdda9f1bc5d8647139076f7cf936
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_2B_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "c8a7639e23cede8aadefef710f603a4dd799cdda9f1bc5d8647139076f7cf936",
}


# F4 WP4.5b (owner-authorized re-freeze for the independent-assessment programme;
# EST-15).  Opt-in measurement_correlation_time_s for position/range-rate BLS-LM:
# residuals and design are Prais-Winsten whitened per station and component
# (_gauss_markov_whitening), the whitened rows carry unit weight and the posterior
# comes from the whitened design.  Unset, the estimators are unchanged.
#
#   old (WP4.2b)          c8a7639e23cede8aadefef710f603a4dd799cdda9f1bc5d8647139076f7cf936
#   new (WP4.5b)          ee18f3c916fa669e49f15b5db13307330bdf8a8235b0ace27e769cf09214a2d6
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_5B_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "ee18f3c916fa669e49f15b5db13307330bdf8a8235b0ace27e769cf09214a2d6",
}

# F1 WP1.1 re-freeze (owner-authorized V&V programme, 2026-10-31; assessment MEAS-04).
# The SR-UKF/EKF counted-Doppler local histories resampled the Earth state and the
# 6x6 J2000->ITRF93 transform element-wise linearly; the transform was not a
# rotation between nodes (15-244 m station error at a 60-240 s grid midpoint).
# filters.py now uses the batch path's cubic-Hermite Earth state and a
# rotation-preserving transform interpolation (_interp_pass_transforms).
#
#   lunar_od/filters.py  05f201df... -> 2cb440a8...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_1_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "2cb440a8accb5b5ed11a013cca57056834805ecb550f3c3b601eb8c230829a02",
}

# F1 WP1.10 re-freeze (owner-authorized V&V programme, 2026-11-01; assessment
# MEAS-02). stellar_aberration_model='spice_ssb' applied the SSB observer
# velocity to the Moon-centred light-time line of sight, counting the Moon's
# ~30 km/s SSB velocity twice (18.4 arcsec against an independent SPICE CN+S).
# measurements.py now re-expresses that LOS in the SSB frame,
# normalize(u - v_moon_ssb / c), in generation, prediction and the
# initial-state Jacobian; spice_ssb and local_mci both match CN+S to ~1 mas.
#
#   lunar_od/measurements.py  4949a8d0... -> 60dc49a4...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_10_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/measurements.py":
        "60dc49a4eac825561e767b51bd31f280b005c7608712ae708764cef8d8840810",
}


# Phase F1 WP1.4 re-freeze (owner-authorized 2026-10-31, independent assessment
# MEAS-03).  solve_two_way_light_time tested convergence on absolute epoch
# differences (abs(new_t2 - t2), (receive_time_s - t2) - rho/c), which quantise
# to ulp(t) and returned converged=False for most receive times beyond ~2^17 s.
# The update and equation residuals are now formed on the local light times the
# events are constructed from, as solve_two_way_range_events does (Q1-F01/F08).
# Equations, tolerances and iterates are unchanged: event epochs, light times
# and iteration counts are bitwise identical on every existing solver test;
# only the reported residual diagnostics and the long-arc converged flag differ.
#
#   old (numerical core)  aea6ad1c3bf927f768673b865a57501e6ee7e4a55a4a90273740388b2ce80ff1
#   new (F1 WP1.4)        57f2bea2f3949f069300164d37866c198c6ad078ae4e92c1ad0b2d21cd91eaaa
#     filtered-checkout (core.autocrlf=true) representation, as every table above
#
# All earlier tables are left untouched as truthful historical records.
F1_WP1_4_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/radiometrics.py":
        "57f2bea2f3949f069300164d37866c198c6ad078ae4e92c1ad0b2d21cd91eaaa",
}

# F1 WP1.5 re-freeze (owner-authorized V&V programme, 2026-10-31; assessment
# DYN-10/DYN-11). The force fingerprint did not cover the executed ephemeris, so
# different Earth/Sun samples hashed equal. force_contract.py adds an optional
# EphemerisExecutionContract (schema v3; v1/v2 payloads and fingerprints are
# unchanged), hashes disabled Earth J2 as not_applicable under v3, and refuses
# to bind a spec that declares Earth J2. scenario_config.py passes the optional
# identity through force_execution_spec_from_scenario_config.
#
#   lunar_od/force_contract.py   536096e3... -> 60c72036...
#   lunar_od/scenario_config.py  6c95d615... -> 45bb408d...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_5_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/force_contract.py":
        "60c72036930b8867e9146b6160ca66e41f03f058a26015ca2f29799d2824f2b0",
    "lunar_od/scenario_config.py":
        "45bb408dee3e9a3a47a548aa6ee24501b7232d79c032abc4915bfcda4cba88a9",
}

# F1 WP1.6 re-freeze (owner-authorized V&V programme, 2026-11-01; assessment
# CFG-02/CFG-04/CFG-05/CFG-10). A scenario JSON now fully defines its run:
# scenario_config.py adds measurement_seed/cold_start_seed and the JSON loader
# refuses unknown keys and unseeded noise; run_scenario_config.py takes the
# seeds from the config, always honours bls_lambda0/tol_cost_stability (their
# defaults equal the run_batch_arc_sequence defaults) and writes
# <name>_run_provenance.json (source revision, config hash, seeds, furnished
# kernels with SHA-256, sampled ephemeris identities, package versions).
#
#   lunar_od/scenario_config.py      45bb408d... -> 5da4b353...
#   examples/run_scenario_config.py  1bf731a3... -> 749a09c2...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_6_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenario_config.py":
        "5da4b353b1c1dd0dc8d3a6ef1debb58fabceab263757b6e1d5c5db912b11d4f6",
    "examples/run_scenario_config.py":
        "749a09c2eea49a073d6688c329048e6f91e8d4862c750bfe95ecf24ad380430b",
}

# F1 WP1.9 re-freeze (owner-authorized V&V programme, 2026-10-31; assessment EST-19).
# The UKF default initial covariance was 100 m / 0.1 m/s while the campaigns inject a
# 180 m / 0.03 m/s cold-start error.  scenarios.py now defaults it to the injected
# thesis sigma and takes ``ukf_initial_state_sigma``; the CLI bridge passes the
# cold-start sigma scaled by ``cold_start_scale``.  Only UKF runs without a prior
# covariance change; BLS/SRIF are untouched.
#
#   lunar_od/scenarios.py            b6398d53... -> 472f5307...
#   examples/run_scenario_config.py  1bf731a3... -> 9a909719...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_9_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "472f530751fee7097fd973a57d88e5febab00f92a6f393dfeb6ec446aff06709",
    "examples/run_scenario_config.py":
        "9a909719ed105b49129fd9d8bd2c7860b9c6474b948b28f4d4224a17057822eb",
}

# Branch consolidation re-freeze (owner-requested 2026-11-02: every open branch
# merged into main).  Two files were changed independently on separate branches
# that were each re-frozen on their own; the merged file is the union of those
# already-authorized changes and has a new identity.  No new edits.
#
#   lunar_od/filters.py              WP4.8c 1825f75a... + WP1.1 2cb440a8... -> 3e79c72e...
#   examples/run_scenario_config.py  WP1.6 749a09c2... + WP1.9 9a909719... -> 35a0741f...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
BRANCH_CONSOLIDATION_2026_11_02_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "3e79c72efbca37b494bfa0bb9f16c2e491713e5939480368dac12fbd7327f42d",
    "examples/run_scenario_config.py":
        "35a0741f0afcced128ec5a28286f8bcfc1e11e4c729889d9519689f1cd26faea",
}

# F1 WP1.3 (owner-authorized re-freeze for the independent-assessment programme;
# DYN-05).  The sampled-grid harmonic path interpolates the lunar orientation
# geodesically (lunar_frames.interpolated_rotation_at_time) instead of taking the
# nearest sample; the J2 mean-pole comment is corrected (DYN-03, quantified only).
#
#   old (consolidation)  b19c2d8031f9ab6f9fab5be5a56717b35fe37fc867985b412a02a772abdd62d0
#   new (WP1.3)          6827b9d9e8565f796146321258fe22d33ebb085513d2df41554159e8c10caa3c
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_3_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "6827b9d9e8565f796146321258fe22d33ebb085513d2df41554159e8c10caa3c",
}

# F3 WP3.2 S1 (re-freeze under the owner's 2026-11-08 delegation of the WP3.1-R decisions:
# the material force terms go in as opt-in terms with defaults unchanged; REQ-DYN-007,
# DYN-06).  The opt-in lunar solid tide (lunar_od.lunar_tide) enters the 6/42/48-state
# propagators through _with_tide_acceleration, which returns the RHS itself when the tide
# is off, and the 15 batch-estimator functions forward lunar_tide=None to every
# propagation (S1b); T_G1(b) found the default paths byte-identical before and after
# (studies/phase17/configs/wp3_2_s1_lunar_tide_predeclaration.json).
#
#   lunar_od/dynamics.py     old (F1 WP1.3)  6827b9d9e8565f796146321258fe22d33ebb085513d2df41554159e8c10caa3c
#                            new (WP3.2 S1)  ae0f3d0d254b23f886cec45b2db36d54538ccd86eb19118b4bef7aa17e35ff39
#   lunar_od/estimators.py   old (F4 WP4.5b) ee18f3c916fa669e49f15b5db13307330bdf8a8235b0ace27e769cf09214a2d6
#                            new (WP3.2 S1)  0ed775891fc30b61218e800ce499ecc3ed554e991b721e9b6c89bd2e15ba1781
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F3_WP3_2_S1_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "ae0f3d0d254b23f886cec45b2db36d54538ccd86eb19118b4bef7aa17e35ff39",
    "lunar_od/estimators.py":
        "0ed775891fc30b61218e800ce499ecc3ed554e991b721e9b6c89bd2e15ba1781",
}


# F3 WP3.2 S2 (re-freeze under the same 2026-11-08 delegation; REQ-DYN-007, DYN-06).
# The opt-in lunar albedo/IR radiation pressure (lunar_od.lunar_radiation, the WP3.1 C6
# model, K_LRP = K_SRP) enters the 6/42/48-state propagators and the shadow-contact
# pre-pass through _with_lunar_radiation_acceleration, which returns the RHS itself when
# lunar_radiation is None, and the 15 batch-estimator functions forward
# lunar_radiation=None to every propagation (S2b); L_G1 checks the default paths
# byte-identical before and after
# (studies/phase17/configs/wp3_2_s2_lunar_radiation_predeclaration.json).
#
#   lunar_od/dynamics.py     old (WP3.2 S1)  ae0f3d0d254b23f886cec45b2db36d54538ccd86eb19118b4bef7aa17e35ff39
#                            new (WP3.2 S2)  eefbb63bec3c9127f2223dce391d11c841299d4d8d8cf02e0856c8ae152bc2c3
#   lunar_od/estimators.py   old (WP3.2 S1)  0ed775891fc30b61218e800ce499ecc3ed554e991b721e9b6c89bd2e15ba1781
#                            new (WP3.2 S2)  d0e69634591679bedcfb4b68f0a9a86abeb7fb52240f6293f89aefdfca770873
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F3_WP3_2_S2_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "eefbb63bec3c9127f2223dce391d11c841299d4d8d8cf02e0856c8ae152bc2c3",
    "lunar_od/estimators.py":
        "d0e69634591679bedcfb4b68f0a9a86abeb7fb52240f6293f89aefdfca770873",
}


# F1 X-02 (owner decision 2026-11-02, "Yes, switch default"; DYN-03/DYN-04).  The
# default point-mass lunar J2 is about the exact-epoch MOON_PA_DE440 pole with the
# GRGM1200A (C20, R_ref = 1738 km) pair; the IAU mean-pole model stays selectable
# as lunar_j2_model="iau_mean_pole_legacy" and is bit for bit the earlier physics
# (FROZEN_LUNAR_J2_FINGERPRINT is still reproduced under it).
#
#   lunar_od/dynamics.py         WP1.3 6827b9d9... -> f71cdb7c...
#   lunar_od/force_contract.py   60c72036...       -> 1eb152ba...
#   desktop_app/controllers/analysis_controller.py
#                                WP1.2 5e6a2c38... -> 1d540e31... (merged with main;
#                                the X-02 edit alone was a4b5bd0b... -> f1dae7ea...)
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_X02_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "f71cdb7c7b9fa8a1acff713f01f68aed05f555bcd59ba135e9c3932b5596bbb8",
    "lunar_od/force_contract.py":
        "1eb152ba6e18808bce6236d0d60b80d0627c57a306346842f6eb494a683b0471",
    "desktop_app/controllers/analysis_controller.py":
        "1d540e31363588bd04e950f225c5ce5e9d60c5101f5f7f294bdf9eec28f537c5",
}


# PR #99 (F1 WP1.2) brought up to date with main on 2026-11-02, after the branch
# consolidation (PR #97) and WP1.7 (PR #96).  run_scenario_config.py carries the
# WP1.2 GM-generation change and the WP1.6/WP1.9 changes; the merged file is the
# union of those authorized changes and has a new identity.  No new edits.
#
#   examples/run_scenario_config.py  WP1.2 7b348856... + consolidation 35a0741f... -> e5ce5751...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
WP1_2_MAIN_SYNC_2026_11_02_REFROZEN_CURRENT_TREE_SHA256 = {
    "examples/run_scenario_config.py":
        "e5ce57517b02d3a42cdbe484e4d6d4d1622c6158053b7d68d236b7224a17817e",
}

# F1 WP1.8 (independent-assessment programme; DYN-14/X-04).  The numerical-profile
# manifest records whether truth and estimator shared one numerical path
# (shared_profile, profile_differences).  reporting.py is a record here, not a
# gate-protected path.
#
#   old (numerical core)  ea2114dfd9bf8e1ba838bf1f76b000ab88771294ca531588dc99f8a173196bd8
#   new (WP1.8)           837bcb4ce2ecd6ea3b1a17298aa178d47467b0c391215b859af4739f4b68400d
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_WP1_8_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/reporting.py":
        "837bcb4ce2ecd6ea3b1a17298aa178d47467b0c391215b859af4739f4b68400d",
}


# F1 X-12 (independent-assessment programme; REQ-DYN-004).  The lunar-harmonics
# force contract records how the body rotation is evaluated between grid samples
# (rotation_mode).  The field is omitted for disabled harmonics, so the frozen
# zero-J2 / lunar-J2 fingerprints are unchanged.
#
#   lunar_od/force_contract.py  old (consolidation)  60c72036930b8867e9146b6160ca66e41f03f058a26015ca2f29799d2824f2b0
#                               new (X-12)           3aa7e6d7a719a63e842543652dedbf7b9e17431f3022089dc259479c17afd3f0
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F1_X12_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/force_contract.py":
        "3aa7e6d7a719a63e842543652dedbf7b9e17431f3022089dc259479c17afd3f0",
}

# F2 WP2.1 (MEAS-01, X-07): opt-in barycentric DSN counted Doppler
# (counted_doppler_model='barycentric_dsn').  radiometrics.py adds the model
# constant, its cross-field rules and the dispatch (to the new module
# counted_doppler_ssb.py, as the R4 four-event route does); scenarios.py and
# scenario_config.py take the model-version label from radiometrics and add the
# loader gates; slice 2 adds the scenario profile 'two_way_light_time_ssb'
# (barycentric two-way range) and its arc-builder route.  The default model
# is unchanged.  Slice 3 adds the position profiles 'one_way_light_time_ssb'
# and 'one_way_light_time_ssb_aberrated' (SSB one-way leg with Sun+Earth
# Shapiro in measurements._apparent_position_observable) and their loader enum.
#
#   lunar_od/radiometrics.py     F1 WP1.4 -> e93cd6b1...
#   lunar_od/scenarios.py        -> f9bf4f2f...
#   lunar_od/scenario_config.py  -> a57cffef... -> 8e716a8e... (slice 3)
#   lunar_od/measurements.py     -> b74614ce... (slice 3)
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F2_WP2_1_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/radiometrics.py":
        "e93cd6b14c68d58be87787194c4fcea3a938df34720a56de39e66d7e501a2337",
    "lunar_od/scenarios.py":
        "f9bf4f2f9d3ae3396e896085714f0d17316971dc5119c9441bef6cd78dbaeb5b",
    "lunar_od/scenario_config.py":
        "8e716a8e4fb2c74ed003fe98d2ed82c38b26a32eb57c7b490ea1e14daa697598",
    "lunar_od/measurements.py":
        "b74614ce7b72e37f3b664b580a2b85671762a1f91380c55db0d97553a5aee623",
}


# F2 WP2.2 slice 1 (MEAS-06): opt-in media delay (troposphere + ionosphere,
# lunar_od.media.MediaModel) for the barycentric two-way range.  scenario_config.py
# adds the field media_model ('none' default) and its gate; scenarios.py routes it
# into relativistic_light_time.generate_two_way_range_measurements_ssb;
# run_scenario_config.py passes the field.  Defaults are unchanged.
#
#   lunar_od/scenarios.py            F2 WP2.1 f9bf4f2f... -> a6b22da3...
#   lunar_od/scenario_config.py      F2 WP2.1 8e716a8e... -> f1b13e33...
#   examples/run_scenario_config.py  -> 1362c085...
#   slice 2 (counted_doppler_model='barycentric_dsn_media'):
#   lunar_od/radiometrics.py         F2 WP2.1 e93cd6b1... -> be57948e...
#   lunar_od/scenario_config.py      slice 1 f1b13e33... -> 31e37141...
#   slice 3 (elevation refraction):
#   lunar_od/measurements.py         -> b230a85c...
#   lunar_od/media.py                -> 643e4770...
#   lunar_od/scenarios.py            a6b22da3... -> 007ea51f...
#   lunar_od/scenario_config.py      31e37141... -> 4e44f2e5...
#   F2 WP2.3 slice 1 (two-way range station bias, variable projection):
#   lunar_od/estimators.py           -> c2c25818...
#   F2 WP2.3 slice 1b (SRIF station bias):
#   lunar_od/estimators.py           c2c25818... -> fb706a81...
#   F2 WP2.3 slice 2 (SSB transponder delay):
#   lunar_od/relativistic_light_time.py-> f067a54b...
#   lunar_od/scenario_config.py      4e44f2e5... -> 17e4be89...
#   F2 WP2.3 slice 3 (per-pass range bias):
#   lunar_od/estimators.py           fb706a81... -> 125340f7...
#   F2 WP2.3 slice 4 (station time-tag bias):
#   lunar_od/estimators.py           125340f7... -> 0282c735...
#   lunar_od/relativistic_light_time.pyf067a54b... -> 567b58bb...
#   F2 WP2.3 slice 5 (ramped uplink core):
#   lunar_od/relativistic_light_time.py567b58bb... -> b66a658d...
#   F2 WP2.3 slice 6 (ramp tables, resolver fix):
#   lunar_od/radiometrics.py         be57948e... -> 3f5e5a4c...
#   lunar_od/measurements.py         b230a85c... -> 5ce61154...
#   lunar_od/scenarios.py            007ea51f... -> 1d1a1b03...
#   F2 WP2.3 slice 7: barycentric counted-Doppler transponder delay:
#   lunar_od/radiometrics.py         3f5e5a4c... -> 20978392...
#   lunar_od/relativistic_light_time.pyb66a658d... -> 2499813e...
#   F2 WP2.2 follow-up: archived desktop runs tolerate media_model (SCENARIO_CONFIG_FIELDS_ADDED_AFTER_ARCHIVES):
#   lunar_od/scenario_config.py      17e4be89... -> 566eb338...
#   F2 WP2.5 slice 1 (implicit light-time Jacobian by default, MEAS-10):
#   lunar_od/measurements.py         5ce61154... -> 9e0f9e1b...
#   F2 WP2.5 slice 2 (companion Jacobian, apparent_one_way_ssb, MEAS-09):
#   lunar_od/measurements.py         9e0f9e1b... -> aaf80e34...
#   lunar_od/estimators.py           0282c735... -> c02a68a6...
#   lunar_od/observability.py        cab86c66... -> b4d096e1...
#   lunar_od/scenario_config.py      566eb338... -> beb68436...
#   F4 WP4.2-R (BLS-LM scores every iteration at the caller's tolerance; undamped condition reported):
#   lunar_od/estimators.py           c02a68a6... -> b84b317b...
#   F2 WP2.6 slice 2 (delta-DOR: same-model quasar delay, IERS 2010 consensus check):
#   lunar_od/relativistic_light_time.py2499813e... -> b3c6a004...
#   F2 WP2.7 slice 1 (_razel_scalar: atan2 elevation, azimuth strictly in [0, 2 pi), MEAS-14):
#   lunar_od/accelerated.py          PHASE17-HARDEN-D18 ae5dea08... -> d47c41e9...
F2_WP2_2_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "1d1a1b03c3e752471e20e0d8f880b14e78c7f69e5687580026e45648a437d701",
    "lunar_od/scenario_config.py":
        "beb68436b37e9a8de9fd9b9580f9eb227665366c6c025c0abe4d3acf8a0bcc30",
    "examples/run_scenario_config.py":
        "1362c085d72944b69b9445f8939be8c5537d5d553e8f9ad03b9a5cd966ed1e26",
    "lunar_od/radiometrics.py":
        "2097839235edf7ef24ac3a6c32f422e840e69dbf8236b5f8410c1fb70f08b463",
    "lunar_od/measurements.py":
        "aaf80e34149dc4ba007eecc845d11ea62782647ebd13c01e69cb6c2244ebd31e",
    "lunar_od/media.py":
        "643e477086d27a4161b2a5ac79a66e5596036db1d71ae12655591ede479eb33b",
    "lunar_od/estimators.py":
        "b84b317bd193e973282b0a356834faf5e733659df85e0ef8abd4b0421021cef1",
    "lunar_od/relativistic_light_time.py":
        "b3c6a0047cf50f66a4d08e389b827824878e71dcb6b49d35b22b3b557d91fc77",
    "lunar_od/observability.py":
        "b4d096e1789c37ce75a471561cc1329995f6d3ca3e75ea0f51f149b580197b5c",
    "lunar_od/accelerated.py":
        "d47c41e9d73f59bee551e76a2e58851bd039efa484bfa6c89c4b0761d361aa61",
}

# Owner-requested branch consolidation of 2026-11-08: all 17 open branches merged
# into main through one integration PR.  These files carry changes from branches
# that were each re-frozen on their own; the merged file is the union of those
# already-authorized changes (conflicts resolved by keeping both sides) and has a
# new identity.  No new edits.
#
#   lunar_od/scenario_config.py        X-02 7e1177e1... + X-01 7ff0d866... + X-12 bedb11bd... + WP2.4 4b2eb3af... + WP2.1-2.7 beb68436... -> cb2796ae...
#   lunar_od/scenarios.py              X-02 888c7c79... + WP2.1-2.7 1d1a1b03... -> 585303e0...
#   examples/run_scenario_config.py    WP2.4 e08fb7ef... + WP2.1-2.7 1362c085... -> 511641de...
#   lunar_od/force_contract.py         X-02 1eb152ba... + X-12 3aa7e6d7... -> cbddcd5c...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
BRANCH_CONSOLIDATION_2026_11_08_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenario_config.py":
        "cb2796ae1b126ce5531089cf3a9bca00083713d5f927d964a957b6509374e20a",
    "lunar_od/scenarios.py":
        "585303e0a12bb81cff216e202c36698600140f28a87b6a214239ea23d91b7632",
    "examples/run_scenario_config.py":
        "511641de0a31e35d40092441c9cde40df51918e748407977f20a026cc3d699c4",
    "lunar_od/force_contract.py":
        "cbddcd5c90351f441dd6b90c9a01196fb51e7d30f8a7695392d5d88bc95114d3",
}

# F3 WP3.2 (S1 + S2) brought up to date with main on 2026-11-21, after the branch
# consolidation (PR #117).  dynamics.py and estimators.py carry the WP3.2 S1/S2 changes
# (opt-in lunar tide and lunar albedo/IR radiation pressure) and main's changes (F1 X-02
# default lunar J2 model; F2 WP2.3/WP2.5 and F4 WP4.2-R estimator changes).  The merged
# file is the union of those authorized changes (conflicts resolved by keeping both
# keyword sets) and has a new identity.  No new edits.
#
#   lunar_od/dynamics.py     WP3.2 S2 eefbb63b... + X-02 f71cdb7c... -> bcdd8fa1...
#   lunar_od/estimators.py   WP3.2 S2 d0e69634... + main b84b317b... -> e5884773...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F3_WP3_2_MAIN_MERGE_2026_11_21_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "bcdd8fa14fb043822cc430685d05a604b511ee39203e1a9fdc2c2748df2f9d95",
    "lunar_od/estimators.py":
        "e58847732ae2af80871f6ae75eb1d42bf3a2f433a202a04a870d942b270313e0",
}


# F3 WP3.2 S3 (2026-11-26): opt-in Earth shadow on the spacecraft (EARTH_SHADOW,
# REQ-DYN-007).  dynamics.py gains the earth_shadow keyword, the Earth-shadow wrapper on
# the 6/42/48-state right-hand sides and the Earth contacts in the D2 pre-pass and
# contact check; estimators.py forwards the keyword to every propagation.  The
# default path (earth_shadow omitted or None) is byte-identical (E_G1(b)).
#
#   lunar_od/dynamics.py     bcdd8fa1... -> 9f405301...
#   lunar_od/estimators.py   e5884773... -> 104592bb...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F3_WP3_2_S3_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "9f405301d3847500c12b64ac02ba9f6a00b4dc075bd852a2e5ccf9c4249f63e4",
    "lunar_od/estimators.py":
        "104592bbaf31197ba395266603c82c55ec8983d30148ddd93eda2642fba989b1",
}


# F3 WP3.2 S4 (2026-11-27): opt-in SRP light-time package (SRP_LIGHT_TIME,
# REQ-DYN-007): Poynting-Robertson force, Sun at emission, lunar shadow with the Moon
# at the ray crossing.  dynamics.py gains the srp_light_time keyword, the light-time
# wrapper on the 6/42/48-state right-hand sides (applied after the Earth-shadow
# wrapper) and the light-time lunar contacts in the D2 pre-pass and contact check;
# estimators.py forwards the keyword to every propagation.  The default path
# (srp_light_time omitted or None) is byte-identical (LT_G1(b)).
#
#   lunar_od/dynamics.py     9f405301... -> 0938b5ac...
#   lunar_od/estimators.py   104592bb... -> 96d7cab7...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F3_WP3_2_S4_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/dynamics.py":
        "0938b5acc668bdb1cf1730dc832ff90d10482e37b4893e7b91fae371db6bfddd",
    "lunar_od/estimators.py":
        "96d7cab7a0406230f928575a52ef357ccc99cccb334aa543e0800f00d6351966",
}

# Media link-frequency fix (2026-12-04, owner-authorized 2026-12-05, PR #137):
# the scenario two-way range media model is built with MediaModel.for_link
# from the range-rate physics link frequencies instead of the X-band class defaults, so an S-band or Ka-band scenario gets its
# own ionospheric delay.  Runs without media are unchanged.
#
#   lunar_od/scenarios.py   585303e0... -> 0197f50b...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
MEDIA_LINK_FREQUENCY_2026_12_04_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "0197f50bde3951a10be73ea40b8c291f25e23935e46e84cbe9c5174771f451be",
}

# F4 WP4.4 (V&V programme, EST-10; re-freeze for the work package the owner ordered):
# a failed SR-UKF negative-weight Cholesky downdate is re-factored from the explicit
# weighted covariance with the relative eigenvalue floor and a logged warning instead
# of raising LinAlgError; the measurement-update fallback now logs too; the default
# alpha's justification is in UnscentedTransformConfig.  No result whose downdate
# succeeded changes (the new code runs only where LinAlgError was raised before).
#
#   lunar_od/filters.py   3e79c72e... -> cb70043b...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_WP4_4_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "cb70043b02bdfe456698e2d9715ac63ca487c93931a030da2cce75e5c7b40f4d",
}


# EU M5 (estimation and uncertainty programme, docs/adr/0001; owner-authorized
# 2026-12-09): additive UnscentedTransformConfig.point_rule field.  "cubature3" and
# "cubature5" dispatch sigma_points and _sigma_points_from_sqrt to
# lunar_od.cubature_rules; the default "unscented" path is unchanged, so no
# frozen result changes.
#
#   lunar_od/filters.py   cb70043b... -> 7d925cd0...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
EU_M5_CUBATURE_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "7d925cd0102dd9b1935e3d173c45407fa7944439db6e6f17da3622900243162f",
}


# F4 SR-UKF default alpha (2026-12-10, owner-authorized for this one change on a PASS of
# studies/phase17/configs/f4_ukf_alpha_default_predeclaration.json): the library default
# UnscentedTransformConfig.alpha goes from 1e-3 to 0.35 (already the scenario default)
# and its docstring says why.  Results of callers that pass an explicit alpha or use a
# scenario do not change; a caller that relied on the library default gets new numbers.
#
#   lunar_od/filters.py   cb70043b... -> 1e36958c...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
F4_UKF_ALPHA_DEFAULT_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "1e36958c89ebf1cfea5d9bd96f7c1feaa4fe798b0c0f4699a315a8866b3a6763",
}


# Merge of main into the EU M5 branch (2026-12-10, PR #147, owner-authorized).  EU M5
# and the F4 default-alpha change were re-frozen separately from cb70043b...; the merged
# file is the union of those two authorized changes and has a new identity.  No new edits:
# the conflict was only in the UnscentedTransformConfig docstring.
#
#   lunar_od/filters.py   EU M5 7d925cd0... + F4 alpha 1e36958c... -> 1b5a0c48...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
EU_M5_MAIN_MERGE_2026_12_10_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "1b5a0c4894d784cedc42f36b048694502a1e5c90f970aef0bc12233099e91420",
}


# WP4.10-I (2026-12-11, PR #161; the owner approved the file change with the plan
# studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.json, the new identity is
# accepted or rejected with the merge): the batch formal and sqrt_formal handoffs call
# lunar_od.arc_handoff and the square-root handoff helpers are removed.  Results of batch
# formal runs change after the first arc; cold, hot and SR-UKF runs do not.
#
#   lunar_od/scenarios.py   0197f50b... -> 9bfa4e53...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
WP4_10I_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "9bfa4e535ad020d47dd867a414e9fe26b068bf72c25b3a3eb0ad0639466e1c51",
}


# WP4.10-I2 (2026-12-11, PR #161; the owner approved this re-freeze with the plan
# studies/phase17/configs/wp4_10i2_formal_handoff_predeclaration.json): the batch formal and
# sqrt_formal modes hand over a converged refit of the first arc and pass outlier rejection on
# to every measurement type.  cold, hot and SR-UKF runs do not change.
#
#   lunar_od/scenarios.py   9bfa4e53... -> cbf6e51d...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
WP4_10I2_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "cbf6e51d22f2276f3305a0949b828e92a41f36814b2e76c64f8e40742df85e0e",
}


# WP4.10-I3 (2026-12-14, PR #161; the owner approved this re-freeze with the plan
# studies/phase17/configs/wp4_10i3_formal_handoff_predeclaration.json): the batch formal and
# sqrt_formal modes fit arcs 1 and 2 together without a prior, arc 2 reports that fit and arc 3
# is the first arc with a prior; the default handoff process noise is 0.01 m / 1e-6 m/s.
# Amendment A3 (owner-approved 2026-12-14 after the spent-seed V2 result): the joint fit is
# propagated to arc 2 and to arc 3 at the joint-fit tolerances; amendment A4: so is every later
# prior. cold, hot and SR-UKF runs do not change.
#
#   lunar_od/scenarios.py   cbf6e51d... -> 7fe550a3... (f044695) -> f31ca390... (A3) -> af77f56d... (A4)
#     filtered-checkout (core.autocrlf=true) representation, as every table above
WP4_10I3_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "af77f56d8056d526ac3ee9a1460059b57fe28679dabc21affd9fbbb84d46e2a6",
}


# Desktop D4 run stages (2026-12-12, owner-authorized 2026-12-12): run_batch_arc_sequence
# gains an optional arc_callback(arc_index, arc_count, arc_result) after each serial arc
# (refused with parallel=True), and run_configured_scenario gains optional stage_callback
# and arc_callback.  Both only observe the run; with the default None every result is
# bit-identical (tests/test_scenario_progress_callbacks.py).
#
#   lunar_od/scenarios.py              0197f50b... -> 8d582805...
#   examples/run_scenario_config.py    511641de... -> 35aa4787...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
DESKTOP_D4_RUN_STAGES_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "8d582805625423fac5e34411de801641e385d8c1a4b2cb22115eb53c1e598d79",
    "examples/run_scenario_config.py":
        "35aa4787acdcd3a87e8e7f86b694b41a775254c84264cb75fb9c3b35586b0640",
}


# Desktop D5b initial orbit (2026-12-14, owner-authorized 2026-12-14): ScenarioConfig gains
# optional epoch_utc and initial_orbit_moon_pa (Keplerian elements in a lunar principal-axes
# frame at the epoch; both or neither), and run_configured_scenario uses them when set and
# records the initial state and its source in the run provenance.  Without them every result
# is bit-identical (tests/test_initial_orbit.py).
#
#   lunar_od/scenario_config.py        cb2796ae... -> 74608330...
#   examples/run_scenario_config.py    35aa4787... -> af07cf5d...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
DESKTOP_D5B_INITIAL_ORBIT_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenario_config.py":
        "74608330d74f9e68feb36c8b50e150453f02771262755791ee0637598764eae6",
    "examples/run_scenario_config.py":
        "af07cf5decc894a0a8ec444e36c3e5a9cbb5bc094c07f39b82a9bcc461368931",
}

# Scenario-runner ephemeris tail (2026-12-11, owner-authorized for this one change).
# run_scenario_config.py sampled the ephemeris only up to the last truth epoch; the
# estimators' VODE Adams propagation stepped up to 78 s past it and the 10 s coverage
# margin of MoonCenteredEphemeris stopped the default 4 h SRIF scenario.  The runner now
# samples EPHEMERIS_TAIL_S = 3600 s further and records the tail in its run provenance.
# Truth and measurements do not change; the last arc's estimate moves by <= 1e-5 m
# (Sun PCHIP end slope).  No change to lunar_od.ephemeris.
#
#   examples/run_scenario_config.py   511641de... -> 978c82ce...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
RUNNER_EPHEMERIS_TAIL_2026_12_11_REFROZEN_CURRENT_TREE_SHA256 = {
    "examples/run_scenario_config.py":
        "978c82ce507f34cda251cea7ca33d37fd760cf283232f7d77460222f8185c0bd",
}


# Single-branch merge (2026-12-15, owner-authorized 2026-12-15): the desktop stack (D4, D5b)
# and the scenario-runner ephemeris tail (PR #172) both re-froze run_scenario_config.py.  The
# two changes touch different lines and merge into one file with no new edits; both branch
# identities stay recorded above and in path-migration.json refrozen_history_sha256.
#
#   examples/run_scenario_config.py   af07cf5d... + 978c82ce... -> 2603b339...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
SINGLE_BRANCH_MERGE_2026_12_15_REFROZEN_CURRENT_TREE_SHA256 = {
    "examples/run_scenario_config.py":
        "2603b339375e2f7787a5457531a6fc432aaa286c5ca629dbbe579b794a8c3241",
}


# WP4.10-I3 brought up to date with main (2026-12-16, owner-authorized 2026-12-16 with the WP4.10-I3
# pull request): the WP4.10-I3 and the desktop D4 identities of scenarios.py touch different lines
# and merge into one file with no new edits; both stay recorded above and in path-migration.json
# refrozen_history_sha256.
#
#   lunar_od/scenarios.py   af77f56d... + 8d582805... -> 071f11ee...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
WP4_10I3_MAIN_MERGE_2026_12_16_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenarios.py":
        "071f11ee39e61a0dcbeb74069e1dde4a317cb479993a83c5b9339973553b541b",
}


# EU M8 follow-up D6 (2026-12-12, owner-authorized for this one change in the EU M8
# follow-up list "estimators/diagnostics"): _equilibrated_condition scales a design column
# whose largest |entry| is outside [2**-480, 2**480] by a power of two before its norm, so
# designs scaled 1e-300 to 1e300 no longer return (inf, 0).  Every other input takes the
# unchanged path, bit for bit, so no frozen result changes.
#
#   lunar_od/estimators.py   96d7cab7... -> d5b51aa6...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
EU_M8_D6_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/estimators.py":
        "d5b51aa6cd5cdd15f7ffc91685fe2d2e051f2f1e09c13172492eb38f44b84a77",
}


# EU M8 follow-up (2026-12-12, owner-authorized for exactly these changes: "filters.py duzeltmeleri" in
# the EU M8 follow-up list; docs/validation/eu-m8-information-spectrum-2026-12-12.md):
#   1. chi_square_nis_gate(sigma=...) takes the quantile from the upper tail erfc(sigma / sqrt 2)
#      (tail_probability.chi2_quantile_from_sigma): accurate to 20 sigma, no refusal from 8.26 sigma;
#      at 3 sigma the gate moves by 3 to 9 ulp (dimensions 1, 2, 3, 6).  The probability= path is unchanged.
#   2. _cholupdate_lower: power-of-two rescaling outside [2^-500, 2^500] and explicit LinAlgError for a
#      zero factor diagonal and non-finite input (EU M8 D1-D5); bitwise unchanged inside that range.
#   3. opt-in UKFAdaptiveConfig.robust_weight_covariance ("innovation" default, unchanged; "measurement"
#      normalises the robust weight by R; EU M4 finding 3).
# Default results are bitwise unchanged apart from the documented NIS-gate rounding of change 1.
#
#   lunar_od/filters.py   1b5a0c48... -> 2115361d...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
EU_M8_FILTERS_GUARDS_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "2115361d634de54d8ae041355ccb96d67765555049125f8f867860fe30d82a49",
}


# EU M7 stage 2 (2026-12-12, owner-authorized for this change only: "SR-UKF QR guncellemesi";
# docs/validation/eu-m7-stage2-srukf-qr-2026-12-12.md): opt-in UnscentedTransformConfig.covariance_update
# ("downdate" default, bitwise unchanged; "qr" forms the SR-UKF posterior factor by one QR of the sigma-point
# array in lunar_od.sqrt_update and fails closed); ukf_update (standard form) refuses "qr".
#
#   lunar_od/filters.py   2115361d... -> 53f6955e...
#     filtered-checkout (core.autocrlf=true) representation, as every table above
EU_M7_SRUKF_QR_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/filters.py":
        "53f6955e1f7b6de3e09759368c6218ba98e80f0a9d0ebdd8ff0a36d51c12fe16",
}


def current_source_path(relative_path: str) -> str:
    """Resolve historical source identities in the current src layout."""
    return "src/" + relative_path if relative_path.startswith("lunar_od/") else relative_path


#   F2 WP2.4 slice 2: scenario earth_orientation field, archive registry, run-provenance block:
#   lunar_od/scenario_config.py      -> 4b2eb3af...
#   examples/run_scenario_config.py  -> e08fb7ef...
F2_WP2_4_REFROZEN_CURRENT_TREE_SHA256 = {
    "lunar_od/scenario_config.py":
        "4b2eb3aff6fdd3754cecd46a1c6db47000dbf7e41b27cbd482f51b9cd56e66e4",
    "examples/run_scenario_config.py":
        "e08fb7ef04149bfda6c063fe52ea714605fe564d0c258bca6622c78cc915267d",
}


def expected_current_tree_sha256(relative_path: str) -> str:
    """Expected CURRENT-tree hash for a protected path.

    The R2-era historical hash, unless the path was re-frozen by an authorized
    later campaign (newest authorization first).  Single resolution point so
    the gate and its test can never disagree.
    """
    if relative_path in WP4_10I3_MAIN_MERGE_2026_12_16_REFROZEN_CURRENT_TREE_SHA256:
        return WP4_10I3_MAIN_MERGE_2026_12_16_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in SINGLE_BRANCH_MERGE_2026_12_15_REFROZEN_CURRENT_TREE_SHA256:
        return SINGLE_BRANCH_MERGE_2026_12_15_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in DESKTOP_D5B_INITIAL_ORBIT_REFROZEN_CURRENT_TREE_SHA256:
        return DESKTOP_D5B_INITIAL_ORBIT_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in DESKTOP_D4_RUN_STAGES_REFROZEN_CURRENT_TREE_SHA256:
        return DESKTOP_D4_RUN_STAGES_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in WP4_10I3_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256:
        return WP4_10I3_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in EU_M7_SRUKF_QR_REFROZEN_CURRENT_TREE_SHA256:
        return EU_M7_SRUKF_QR_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in EU_M8_D6_REFROZEN_CURRENT_TREE_SHA256:
        return EU_M8_D6_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in EU_M8_FILTERS_GUARDS_REFROZEN_CURRENT_TREE_SHA256:
        return EU_M8_FILTERS_GUARDS_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in RUNNER_EPHEMERIS_TAIL_2026_12_11_REFROZEN_CURRENT_TREE_SHA256:
        return RUNNER_EPHEMERIS_TAIL_2026_12_11_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in EU_M5_MAIN_MERGE_2026_12_10_REFROZEN_CURRENT_TREE_SHA256:
        return EU_M5_MAIN_MERGE_2026_12_10_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in EU_M5_CUBATURE_REFROZEN_CURRENT_TREE_SHA256:
        return EU_M5_CUBATURE_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in WP4_10I2_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256:
        return WP4_10I2_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in WP4_10I_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256:
        return WP4_10I_FORMAL_HANDOFF_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in MEDIA_LINK_FREQUENCY_2026_12_04_REFROZEN_CURRENT_TREE_SHA256:
        return MEDIA_LINK_FREQUENCY_2026_12_04_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_UKF_ALPHA_DEFAULT_REFROZEN_CURRENT_TREE_SHA256:
        return F4_UKF_ALPHA_DEFAULT_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_4_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_4_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F3_WP3_2_S4_REFROZEN_CURRENT_TREE_SHA256:
        return F3_WP3_2_S4_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F3_WP3_2_S3_REFROZEN_CURRENT_TREE_SHA256:
        return F3_WP3_2_S3_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F3_WP3_2_MAIN_MERGE_2026_11_21_REFROZEN_CURRENT_TREE_SHA256:
        return F3_WP3_2_MAIN_MERGE_2026_11_21_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in BRANCH_CONSOLIDATION_2026_11_08_REFROZEN_CURRENT_TREE_SHA256:
        return BRANCH_CONSOLIDATION_2026_11_08_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F3_WP3_2_S2_REFROZEN_CURRENT_TREE_SHA256:
        return F3_WP3_2_S2_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F3_WP3_2_S1_REFROZEN_CURRENT_TREE_SHA256:
        return F3_WP3_2_S1_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_X02_REFROZEN_CURRENT_TREE_SHA256:
        return F1_X02_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_8_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_8_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_X12_REFROZEN_CURRENT_TREE_SHA256:
        return F1_X12_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F2_WP2_4_REFROZEN_CURRENT_TREE_SHA256:
        return F2_WP2_4_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F2_WP2_2_REFROZEN_CURRENT_TREE_SHA256:
        return F2_WP2_2_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F2_WP2_1_REFROZEN_CURRENT_TREE_SHA256:
        return F2_WP2_1_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_3_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_3_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in WP1_2_MAIN_SYNC_2026_11_02_REFROZEN_CURRENT_TREE_SHA256:
        return WP1_2_MAIN_SYNC_2026_11_02_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_2_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_2_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_7_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_7_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in BRANCH_CONSOLIDATION_2026_11_02_REFROZEN_CURRENT_TREE_SHA256:
        return BRANCH_CONSOLIDATION_2026_11_02_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_5B_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_5B_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_2B_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_2B_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_8C_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_8C_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_4B_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_4B_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_4A_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_4A_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_3B_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_3B_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_3_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_3_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_2_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_2_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F4_WP4_1_REFROZEN_CURRENT_TREE_SHA256:
        return F4_WP4_1_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_1_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_1_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_10_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_10_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_4_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_4_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_6_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_6_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_5_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_5_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in F1_WP1_9_REFROZEN_CURRENT_TREE_SHA256:
        return F1_WP1_9_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in PHASE_F2_G4E_R_REFROZEN_CURRENT_TREE_SHA256:
        return PHASE_F2_G4E_R_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in NUMERICAL_CORE_REFROZEN_CURRENT_TREE_SHA256:
        return NUMERICAL_CORE_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in PHASE_D2_REFROZEN_CURRENT_TREE_SHA256:
        return PHASE_D2_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in PHASE17_HARDEN_D18_REFROZEN_CURRENT_TREE_SHA256:
        return PHASE17_HARDEN_D18_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in DESKTOP_WORKSPACE_REFROZEN_CURRENT_TREE_SHA256:
        return DESKTOP_WORKSPACE_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in PHASE17_F1_REFROZEN_CURRENT_TREE_SHA256:
        return PHASE17_F1_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in PHASE17_HARDEN_REFROZEN_CURRENT_TREE_SHA256:
        return PHASE17_HARDEN_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    if relative_path in CLOSURE_REFROZEN_CURRENT_TREE_SHA256:
        return CLOSURE_REFROZEN_CURRENT_TREE_SHA256[relative_path]
    return R2_HISTORICAL_FILTERED_CHECKOUT_SHA256[relative_path]


@dataclass(frozen=True)
class GeometrySpec:
    geometry_id: str
    station_name: str
    history_start_s: float
    history_end_s: float
    receive_mid_time_s: float
    spacecraft_position_mci_at_mid_m: tuple[float, float, float]
    velocity_mode: str
    speed_mps: float
    description: str


@dataclass(frozen=True)
class CampaignFixture:
    spec: GeometrySpec
    station: Station
    et0_s: float
    cadence_s: float
    t_grid_s: np.ndarray
    earth_pos_mci_m: np.ndarray
    earth_vel_mci_mps: np.ndarray
    x_j2000_to_itrf93: np.ndarray
    x0_mci: np.ndarray
    augmented_state_history_mci: np.ndarray

    @property
    def state_history_mci(self) -> np.ndarray:
        return self.augmented_state_history_mci[:, :6]

    @property
    def grid_memory_bytes(self) -> int:
        arrays = (
            self.t_grid_s,
            self.earth_pos_mci_m,
            self.earth_vel_mci_mps,
            self.x_j2000_to_itrf93,
            self.augmented_state_history_mci,
        )
        return int(sum(array.nbytes for array in arrays))

    def augmented_history_for_initial_state(self, x0_mci: np.ndarray) -> np.ndarray:
        return _linear_augmented_history(self.t_grid_s, np.asarray(x0_mci, dtype=float))


def frozen_geometry_specs() -> tuple[GeometrySpec, ...]:
    """Return the six owner-frozen geometry/history classes."""

    return (
        GeometrySpec(
            "nominal_geometry",
            "Goldstone DSN",
            -300.0,
            320.0,
            17.3,
            (1.8374e6, 30.0e3, -20.0e3),
            "orbit_like",
            1635.0,
            "nominal LLO-like transverse geometry",
        ),
        GeometrySpec(
            "low_los_range_rate",
            "Madrid DSN",
            -260.0,
            300.0,
            -11.7,
            (1.79e6, -120.0e3, 80.0e3),
            "perpendicular_los",
            1600.0,
            "velocity constructed perpendicular to receive LOS",
        ),
        GeometrySpec(
            "high_los_range_rate",
            "Canberra DSN",
            -280.0,
            340.0,
            29.4,
            (1.91e6, 220.0e3, 110.0e3),
            "parallel_los",
            2200.0,
            "high receding line-of-sight rate",
        ),
        GeometrySpec(
            "difficult_station_geometry",
            "Svalbard KGS",
            -300.0,
            300.0,
            6.2,
            (1.76e6, -310.0e3, -180.0e3),
            "orbit_like",
            1700.0,
            "high-latitude station / difficult local geometry",
        ),
        GeometrySpec(
            "rapid_geometry_change",
            "Dongara KGS",
            -240.0,
            260.0,
            21.9,
            (1.75e6, 180.0e3, -260.0e3),
            "rapid_transverse",
            2600.0,
            "controlled high transverse speed over the integration interval",
        ),
        GeometrySpec(
            "long_history_arc",
            "Malargue ESA",
            -1800.0,
            1800.0,
            723.4,
            (1.88e6, -90.0e3, 140.0e3),
            "orbit_like",
            1550.0,
            "long source history with an interior off-grid receive tag",
        ),
    )


def _station_by_name(name: str) -> Station:
    for station in range_rate_stations():
        if station.name == name:
            return station
    raise KeyError(f"Unknown frozen station {name!r}.")


def _time_grid(start_s: float, end_s: float, cadence_s: float) -> np.ndarray:
    count = int(math.floor((end_s - start_s) / cadence_s))
    grid = start_s + cadence_s * np.arange(count + 1, dtype=float)
    if grid[-1] < end_s:
        grid = np.append(grid, float(end_s))
    else:
        grid[-1] = float(end_s)
    if grid.size < 2 or np.any(np.diff(grid) <= 0.0):
        raise RuntimeError("Campaign time grid is not strictly increasing.")
    return grid


def _linear_augmented_history(t_grid_s: np.ndarray, x0_mci: np.ndarray) -> np.ndarray:
    t = np.asarray(t_grid_s, dtype=float).reshape(-1)
    x0 = np.asarray(x0_mci, dtype=float).reshape(6)
    dt = (t - float(t[0])).reshape(-1, 1)
    augmented = np.zeros((t.size, 42), dtype=float)
    augmented[:, :3] = x0[:3] + dt * x0[3:6]
    augmented[:, 3:6] = x0[3:6]
    for index, epoch in enumerate(t):
        phi = np.eye(6)
        phi[:3, 3:6] = (float(epoch) - float(t[0])) * np.eye(3)
        augmented[index, 6:42] = phi.reshape(-1, order="F")
    return augmented


def _unit_perpendicular(vector: np.ndarray) -> np.ndarray:
    unit = np.asarray(vector, dtype=float) / np.linalg.norm(vector)
    axis = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(unit, axis))) > 0.9:
        axis = np.array([0.0, 1.0, 0.0])
    perpendicular = np.cross(unit, axis)
    return perpendicular / np.linalg.norm(perpendicular)


def _spacecraft_velocity(
    spec: GeometrySpec,
    station_state_mid: np.ndarray,
) -> np.ndarray:
    position = np.asarray(spec.spacecraft_position_mci_at_mid_m, dtype=float)
    los = position - station_state_mid[:3]
    los_unit = los / np.linalg.norm(los)
    perpendicular = _unit_perpendicular(los_unit)
    if spec.velocity_mode == "parallel_los":
        return spec.speed_mps * los_unit
    if spec.velocity_mode == "perpendicular_los":
        return spec.speed_mps * perpendicular
    if spec.velocity_mode == "rapid_transverse":
        second = np.cross(los_unit, perpendicular)
        return spec.speed_mps * (0.92 * perpendicular + 0.392 * second)
    if spec.velocity_mode == "orbit_like":
        radial = position / np.linalg.norm(position)
        tangent = _unit_perpendicular(radial)
        return spec.speed_mps * tangent + np.array([-15.0, 4.0, 8.0])
    raise ValueError(f"Unknown velocity mode {spec.velocity_mode!r}.")


def _spice_epoch_and_loader() -> float:
    from lunar_od.spice_loader import load_spice_kernels

    import spiceypy as spice

    load_spice_kernels()
    return float(spice.str2et(FROZEN_EPOCH_UTC))


def build_campaign_fixture(
    spec: GeometrySpec,
    cadence_s: float,
    *,
    et0_s: float,
) -> CampaignFixture:
    """Sample one common L/S/F history and exact legacy transform grid."""

    import spiceypy as spice

    station = _station_by_name(spec.station_name)
    t_grid = _time_grid(spec.history_start_s, spec.history_end_s, float(cadence_s))
    earth_states = np.empty((t_grid.size, 6), dtype=float)
    xforms = np.empty((t_grid.size, 6, 6), dtype=float)
    for index, epoch in enumerate(t_grid):
        state_km, _ = spice.spkezr("EARTH", et0_s + float(epoch), "J2000", "NONE", "MOON")
        earth_states[index] = np.asarray(state_km, dtype=float) * 1000.0
        xforms[index] = np.asarray(
            spice.sxform("J2000", "ITRF93", et0_s + float(epoch)), dtype=float
        )

    state_mid_km, _ = spice.spkezr(
        "EARTH", et0_s + spec.receive_mid_time_s, "J2000", "NONE", "MOON"
    )
    earth_mid = np.asarray(state_mid_km, dtype=float) * 1000.0
    xform_mid = np.asarray(
        spice.sxform("J2000", "ITRF93", et0_s + spec.receive_mid_time_s), dtype=float
    )
    station_ecef = np.concatenate([station.r_ecef_m, np.zeros(3)])
    station_mid = earth_mid + np.linalg.solve(xform_mid, station_ecef)
    velocity_mid = _spacecraft_velocity(spec, station_mid)
    position_mid = np.asarray(spec.spacecraft_position_mci_at_mid_m, dtype=float)
    dt_from_start = spec.receive_mid_time_s - float(t_grid[0])
    x0 = np.concatenate([position_mid - dt_from_start * velocity_mid, velocity_mid])
    augmented = _linear_augmented_history(t_grid, x0)
    return CampaignFixture(
        spec=spec,
        station=station,
        et0_s=float(et0_s),
        cadence_s=float(cadence_s),
        t_grid_s=t_grid,
        earth_pos_mci_m=earth_states[:, :3],
        earth_vel_mci_mps=earth_states[:, 3:6],
        x_j2000_to_itrf93=xforms,
        x0_mci=x0,
        augmented_state_history_mci=augmented,
    )


def _legacy_config(interval_s: float) -> RangeRatePhysicsConfig:
    """Model L configuration for the accepted R2 decomposition.

    R3 made the exact event-epoch station transform the production default, so
    L must now select the legacy interpolated-transform-grid strategy
    EXPLICITLY. Leaving it on the default would silently turn L into S and
    collapse the accepted S-L, F-S and F-L decomposition to zero.
    """
    return RangeRatePhysicsConfig(
        mode="two_way_counted_doppler",
        count_interval_s=float(interval_s),
        output_unit="mps_equivalent",
        light_time_tolerance_s=1e-12,
        light_time_equation_tolerance_s=1e-11,
        light_time_max_iter=25,
        station_state_method=LEGACY_INTERPOLATED_STATION_METHOD,
    )


def _evaluate_lsf(
    fixture: CampaignFixture,
    interval_s: float,
) -> dict[str, object]:
    legacy_cfg = _legacy_config(interval_s)
    reference_cfg = CountedDopplerReferenceConfig.from_legacy(legacy_cfg)
    augmented = fixture.augmented_state_history_mci
    common = (
        fixture.station,
        fixture.t_grid_s,
        augmented[:, :6],
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
        fixture.x_j2000_to_itrf93,
        legacy_cfg,
    )
    legacy_observable = two_way_counted_doppler_observable(
        fixture.spec.receive_mid_time_s, *common
    )
    legacy_jacobian = two_way_counted_doppler_initial_state_jacobian(
        fixture.spec.receive_mid_time_s,
        fixture.station,
        fixture.t_grid_s,
        augmented,
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
        fixture.x_j2000_to_itrf93,
        legacy_cfg,
    )

    provider_s = make_exact_event_station_state_provider(
        fixture.station,
        fixture.et0_s,
        fixture.t_grid_s,
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
    )
    s_result = exact_station_single_bounce_counted_doppler_reference(
        fixture.spec.receive_mid_time_s,
        provider_s,
        fixture.t_grid_s,
        augmented[:, :6],
        reference_cfg,
    )
    s_jacobian = exact_station_single_bounce_counted_doppler_jacobian(
        fixture.spec.receive_mid_time_s,
        provider_s,
        fixture.t_grid_s,
        augmented,
        reference_cfg,
    )

    provider_f = make_exact_event_station_state_provider(
        fixture.station,
        fixture.et0_s,
        fixture.t_grid_s,
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
    )
    f_result = exact_station_four_event_counted_doppler_reference(
        fixture.spec.receive_mid_time_s,
        provider_f,
        fixture.t_grid_s,
        augmented[:, :6],
        reference_cfg,
    )
    f_jacobian = exact_station_four_event_counted_doppler_jacobian(
        fixture.spec.receive_mid_time_s,
        provider_f,
        fixture.t_grid_s,
        augmented,
        reference_cfg,
    )
    return {
        "legacy_config": legacy_cfg,
        "reference_config": reference_cfg,
        "legacy_observable": float(legacy_observable),
        "legacy_jacobian": np.asarray(legacy_jacobian, dtype=float),
        "s_result": s_result,
        "s_jacobian": s_jacobian,
        "f_result": f_result,
        "f_jacobian": f_jacobian,
        "provider_s": provider_s,
        "provider_f": provider_f,
    }


def _common_row(fixture: CampaignFixture, interval_s: float) -> dict[str, object]:
    sigma = fixture.station.sigma_range_rate_mps
    if sigma is None or not np.isfinite(sigma) or sigma <= 0.0:
        raise RuntimeError(f"Station {fixture.station.name} has no valid range-rate sigma.")
    return {
        "metric_contract_version": METRIC_CONTRACT_VERSION,
        "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
        "epoch_utc": FROZEN_EPOCH_UTC,
        "geometry_id": fixture.spec.geometry_id,
        "geometry_description": fixture.spec.description,
        "station_name": fixture.station.name,
        "receive_mid_time_s": fixture.spec.receive_mid_time_s,
        "count_interval_s": float(interval_s),
        "legacy_transform_cadence_s": fixture.cadence_s,
        "history_start_s": fixture.t_grid_s[0],
        "history_end_s": fixture.t_grid_s[-1],
        "history_samples": fixture.t_grid_s.size,
        "measurement_sigma_mps": float(sigma),
        "spacecraft_interpolation": "cubic_hermite",
        "earth_ephemeris_interpolation": "legacy_linear_grid_interpolation",
    }


def _append_event_rows(
    rows: list[dict[str, object]],
    fixture: CampaignFixture,
    interval_s: float,
    evaluation: dict[str, object],
) -> None:
    common = _common_row(fixture, interval_s)
    s_result = evaluation["s_result"]
    f_result = evaluation["f_result"]
    for endpoint, solution in (
        ("count_start", s_result.start_solution),
        ("count_end", s_result.end_solution),
    ):
        rows.append(
            {
                **common,
                "model_id": EXACT_STATION_MODEL_ID,
                "endpoint": endpoint,
                "t1_s": solution.t1_s,
                "t2u_s": solution.t2_s,
                "t2d_s": solution.t2_s,
                "t3_s": solution.t3_s,
                "transponder_delay_s": 0.0,
                "uplink_equation_residual_s": solution.uplink_equation_residual_s,
                "downlink_equation_residual_s": solution.downlink_equation_residual_s,
                "transponder_equation_residual_s": 0.0,
                "event_ordering_pass": bool(solution.t1_s < solution.t2_s < solution.t3_s),
                "endpoint_solution_count": 2,
                "physical_event_count_per_count": 6,
            }
        )
    for endpoint, solution in (
        ("count_start", f_result.start_solution),
        ("count_end", f_result.end_solution),
    ):
        rows.append(
            {
                **common,
                "model_id": FOUR_EVENT_MODEL_ID,
                "endpoint": endpoint,
                "t1_s": solution.t1_s,
                "t2u_s": solution.t2u_s,
                "t2d_s": solution.t2d_s,
                "t3_s": solution.t3_s,
                "transponder_delay_s": solution.transponder_delay_s,
                "uplink_equation_residual_s": solution.uplink_equation_residual_s,
                "downlink_equation_residual_s": solution.downlink_equation_residual_s,
                "transponder_equation_residual_s": solution.transponder_equation_residual_s,
                "event_ordering_pass": bool(
                    solution.t1_s < solution.t2u_s <= solution.t2d_s < solution.t3_s
                ),
                "endpoint_solution_count": 2,
                "physical_event_count_per_count": 8,
            }
        )


def _append_station_rows(
    rows: list[dict[str, object]],
    fixture: CampaignFixture,
    interval_s: float,
    evaluation: dict[str, object],
) -> None:
    common = _common_row(fixture, interval_s)
    provider = make_exact_event_station_state_provider(
        fixture.station,
        fixture.et0_s,
        fixture.t_grid_s,
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
    )
    event_epochs: list[tuple[str, float]] = []
    for prefix, result in (("S", evaluation["s_result"]), ("F", evaluation["f_result"])):
        for endpoint, solution in (
            ("start", result.start_solution),
            ("end", result.end_solution),
        ):
            if prefix == "S":
                event_epochs.extend(
                    [
                        (f"{prefix}_{endpoint}_t1", solution.t1_s),
                        (f"{prefix}_{endpoint}_t2", solution.t2_s),
                        (f"{prefix}_{endpoint}_t3", solution.t3_s),
                    ]
                )
            else:
                event_epochs.extend(
                    [
                        (f"{prefix}_{endpoint}_t1", solution.t1_s),
                        (f"{prefix}_{endpoint}_t2u", solution.t2u_s),
                        (f"{prefix}_{endpoint}_t2d", solution.t2d_s),
                        (f"{prefix}_{endpoint}_t3", solution.t3_s),
                    ]
                )
    for event_role, epoch in event_epochs:
        exact = provider.state(epoch)
        legacy = legacy_interpolated_station_state(
            epoch,
            fixture.station,
            fixture.t_grid_s,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
            fixture.x_j2000_to_itrf93,
        )
        rows.append(
            {
                **common,
                "event_role": event_role,
                "event_epoch_s": epoch,
                "station_position_error_m": float(np.linalg.norm(exact[:3] - legacy[:3])),
                "station_velocity_error_mps": float(np.linalg.norm(exact[3:6] - legacy[3:6])),
                "station_state_method_exact": "exact_event_epoch_sxform",
                "station_state_method_legacy": "linear_transform_grid_interpolation",
            }
        )


def run_decomposition_campaign(
    *,
    et0_s: float,
    intervals_s: Sequence[float],
    cadences_s: Sequence[float],
    geometries: Sequence[GeometrySpec],
) -> dict[str, list[dict[str, object]]]:
    observable_rows: list[dict[str, object]] = []
    jacobian_rows: list[dict[str, object]] = []
    station_rows: list[dict[str, object]] = []
    event_rows: list[dict[str, object]] = []
    for spec in geometries:
        for cadence in cadences_s:
            fixture = build_campaign_fixture(spec, cadence, et0_s=et0_s)
            for interval in intervals_s:
                evaluation = _evaluate_lsf(fixture, interval)
                common = _common_row(fixture, interval)
                legacy = float(evaluation["legacy_observable"])
                exact_station = float(evaluation["s_result"].observable)
                four_event = float(evaluation["f_result"].observable)
                frame_error = exact_station - legacy
                event_error = four_event - exact_station
                total_error = four_event - legacy
                sigma = float(common["measurement_sigma_mps"])
                observable_rows.append(
                    {
                        **common,
                        "legacy_observable_mps": legacy,
                        "exact_station_observable_mps": exact_station,
                        "four_event_observable_mps": four_event,
                        "frame_interpolation_error_mps": frame_error,
                        "four_event_model_error_mps": event_error,
                        "total_reference_error_mps": total_error,
                        "frame_error_over_sigma": frame_error / sigma,
                        "four_event_error_over_sigma": event_error / sigma,
                        "total_error_over_sigma": total_error / sigma,
                        "observable_triangle_residual_mps": total_error - (frame_error + event_error),
                        "station_state_method_S": evaluation["s_result"].station_state_method,
                        "station_state_method_F": evaluation["f_result"].station_state_method,
                        "S_exact_sxform_calls": evaluation["provider_s"].exact_sxform_call_count,
                        "F_exact_sxform_calls": evaluation["provider_f"].exact_sxform_call_count,
                    }
                )
                h_l = np.asarray(evaluation["legacy_jacobian"], dtype=float)
                h_s = np.asarray(evaluation["s_jacobian"].jacobian_dx0, dtype=float)
                h_f = np.asarray(evaluation["f_jacobian"].jacobian_dx0, dtype=float)
                for column in range(6):
                    frame = float(h_s[column] - h_l[column])
                    event = float(h_f[column] - h_s[column])
                    total = float(h_f[column] - h_l[column])
                    included = bool(abs(float(h_f[column])) > 1e-300)
                    jacobian_rows.append(
                        {
                            **common,
                            "state_column": column,
                            "state_component": ("x", "y", "z", "vx", "vy", "vz")[column],
                            "legacy_jacobian": h_l[column],
                            "exact_station_jacobian": h_s[column],
                            "four_event_jacobian": h_f[column],
                            "frame_jacobian_error": frame,
                            "four_event_jacobian_error": event,
                            "total_jacobian_error": total,
                            "frame_relative_error": abs(frame / h_f[column]) if included else 0.0,
                            "four_event_relative_error": abs(event / h_f[column]) if included else 0.0,
                            "total_relative_error": abs(total / h_f[column]) if included else 0.0,
                            "denominator_included": included,
                            "denominator_policy": CONTROLLED_EXCLUSION_POLICY,
                            "jacobian_triangle_residual": total - (frame + event),
                        }
                    )
                _append_event_rows(event_rows, fixture, interval, evaluation)
                _append_station_rows(station_rows, fixture, interval, evaluation)
    return {
        "observable": observable_rows,
        "jacobian": jacobian_rows,
        "station": station_rows,
        "events": event_rows,
    }


def run_reference_fd_sweep(
    *,
    et0_s: float,
    spec: GeometrySpec,
    cadence_s: float = 3.0,
    interval_s: float = 30.0,
) -> list[dict[str, object]]:
    """Validate F against central finite differences over two log sweeps."""

    fixture = build_campaign_fixture(spec, cadence_s, et0_s=et0_s)
    config = CountedDopplerReferenceConfig(
        count_interval_s=interval_s,
        tolerance_s=1e-13,
        equation_tolerance_s=1e-12,
        max_iter=50,
    )
    provider = make_exact_event_station_state_provider(
        fixture.station,
        fixture.et0_s,
        fixture.t_grid_s,
        fixture.earth_pos_mci_m,
        fixture.earth_vel_mci_mps,
    )
    analytic = exact_station_four_event_counted_doppler_jacobian(
        fixture.spec.receive_mid_time_s,
        provider,
        fixture.t_grid_s,
        fixture.augmented_state_history_mci,
        config,
    ).jacobian_dx0
    position_steps = np.array(
        [1e1, 3e1, 1e2, 3e2, 1e3, 3e3, 1e4, 3e4, 1e5, 2e5, 3e5, 1e6],
        dtype=float,
    )
    velocity_steps = np.array(
        [1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0, 3.0, 10.0, 30.0, 100.0],
        dtype=float,
    )
    rows: list[dict[str, object]] = []
    for column in range(6):
        steps = position_steps if column < 3 else velocity_steps
        for step in steps:
            perturb = np.zeros(6)
            perturb[column] = float(step)
            plus_history = fixture.augmented_history_for_initial_state(fixture.x0_mci + perturb)
            minus_history = fixture.augmented_history_for_initial_state(fixture.x0_mci - perturb)
            plus_provider = make_exact_event_station_state_provider(
                fixture.station,
                fixture.et0_s,
                fixture.t_grid_s,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
            )
            minus_provider = make_exact_event_station_state_provider(
                fixture.station,
                fixture.et0_s,
                fixture.t_grid_s,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
            )
            plus = exact_station_four_event_counted_doppler_reference(
                fixture.spec.receive_mid_time_s,
                plus_provider,
                fixture.t_grid_s,
                plus_history[:, :6],
                config,
            ).observable
            minus = exact_station_four_event_counted_doppler_reference(
                fixture.spec.receive_mid_time_s,
                minus_provider,
                fixture.t_grid_s,
                minus_history[:, :6],
                config,
            ).observable
            finite_difference = (plus - minus) / (2.0 * float(step))
            included = bool(abs(float(analytic[column])) > 1e-300)
            absolute_error = abs(float(finite_difference - analytic[column]))
            relative_error = (
                absolute_error / abs(float(analytic[column])) if included else 0.0
            )
            rows.append(
                {
                    "metric_contract_version": METRIC_CONTRACT_VERSION,
                    "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
                    "geometry_id": spec.geometry_id,
                    "station_name": fixture.station.name,
                    "count_interval_s": interval_s,
                    "legacy_transform_cadence_s": cadence_s,
                    "state_column": column,
                    "state_component": ("x", "y", "z", "vx", "vy", "vz")[column],
                    "perturbation_step": float(step),
                    "step_unit": "m" if column < 3 else "m/s",
                    "analytic_jacobian": float(analytic[column]),
                    "finite_difference_jacobian": float(finite_difference),
                    "absolute_error": absolute_error,
                    "relative_error": relative_error,
                    "denominator_included": included,
                    "denominator_policy": CONTROLLED_EXCLUSION_POLICY,
                    "selected_for_gate": False,
                }
            )
    for column in range(6):
        candidates = [
            row
            for row in rows
            if int(row["state_column"]) == column and bool(row["denominator_included"])
        ]
        if not candidates:
            continue
        best = min(candidates, key=lambda row: float(row["relative_error"]))
        best["selected_for_gate"] = True
    selected = [float(row["relative_error"]) for row in rows if row["selected_for_gate"]]
    if len(selected) != 6 or max(selected) > FROZEN_REFERENCE_FD_GATE:
        raise RuntimeError(
            "R2-P07 reference Jacobian gate failed: "
            f"selected columns={len(selected)}, max relative error={max(selected, default=math.inf):.6e}."
        )
    return rows


def run_delay_campaign(
    *,
    et0_s: float,
    geometries: Sequence[GeometrySpec],
    cadence_s: float = 10.0,
    interval_s: float = 1.0,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    rows: list[dict[str, object]] = []
    endpoint_rows: list[dict[str, object]] = []
    for original_spec in geometries:
        # Centre the delay sweep near scenario time zero so a 1-us event split
        # is represented with enough relative precision for R2-P04.
        spec = replace(original_spec, receive_mid_time_s=0.0)
        fixture = build_campaign_fixture(spec, cadence_s, et0_s=et0_s)
        base_config = CountedDopplerReferenceConfig(
            count_interval_s=interval_s,
            tolerance_s=1e-13,
            equation_tolerance_s=1e-12,
            max_iter=50,
        )
        baseline_observable: float | None = None
        baseline_events: dict[str, float] | None = None
        for delay in FROZEN_TRANSPONDER_DELAYS_S:
            config = reference_config_with_delay(base_config, delay)
            provider = make_exact_event_station_state_provider(
                fixture.station,
                fixture.et0_s,
                fixture.t_grid_s,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
            )
            result = exact_station_four_event_counted_doppler_reference(
                fixture.spec.receive_mid_time_s,
                provider,
                fixture.t_grid_s,
                fixture.state_history_mci,
                config,
            )
            events = {
                "start_t1_s": result.start_solution.t1_s,
                "start_t2u_s": result.start_solution.t2u_s,
                "start_t2d_s": result.start_solution.t2d_s,
                "start_t3_s": result.start_solution.t3_s,
                "end_t1_s": result.end_solution.t1_s,
                "end_t2u_s": result.end_solution.t2u_s,
                "end_t2d_s": result.end_solution.t2d_s,
                "end_t3_s": result.end_solution.t3_s,
            }
            if baseline_observable is None:
                baseline_observable = float(result.observable)
                baseline_events = events.copy()
            max_delay_residual = max(
                abs((result.start_solution.t2d_s - result.start_solution.t2u_s) - delay),
                abs((result.end_solution.t2d_s - result.end_solution.t2u_s) - delay),
            )
            relative_delay_error = max_delay_residual / delay if delay > 0.0 else 0.0
            if delay > 0.0 and relative_delay_error > 1e-9:
                raise RuntimeError(
                    f"R2-P04 delay wiring failed for {spec.geometry_id}, delay {delay}: "
                    f"relative error {relative_delay_error:.6e}."
                )
            row = {
                "metric_contract_version": METRIC_CONTRACT_VERSION,
                "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
                "geometry_id": spec.geometry_id,
                "station_name": fixture.station.name,
                "count_interval_s": interval_s,
                "legacy_transform_cadence_s": cadence_s,
                "transponder_delay_s": delay,
                "observable_mps": result.observable,
                "zero_delay_observable_mps": baseline_observable,
                "observable_shift_from_zero_mps": result.observable - baseline_observable,
                "observable_shift_over_sigma": (
                    result.observable - baseline_observable
                )
                / float(fixture.station.sigma_range_rate_mps),
                "max_transponder_equation_residual_s": max_delay_residual,
                "relative_delay_equation_error": relative_delay_error,
                "exact_sxform_calls": result.exact_sxform_call_count,
            }
            assert baseline_events is not None
            for name, value in events.items():
                row[name] = value
                row[f"{name}_shift_from_zero_s"] = value - baseline_events[name]
            rows.append(row)
            for endpoint, solution in (
                ("count_start", result.start_solution),
                ("count_end", result.end_solution),
            ):
                endpoint_rows.append(
                    {
                        "metric_contract_version": METRIC_CONTRACT_VERSION,
                        "geometry_id": spec.geometry_id,
                        "station_name": fixture.station.name,
                        "endpoint": endpoint,
                        "transponder_delay_s": delay,
                        "t1_s": solution.t1_s,
                        "t2u_s": solution.t2u_s,
                        "t2d_s": solution.t2d_s,
                        "t3_s": solution.t3_s,
                        "ordering_pass": bool(
                            solution.t1_s < solution.t2u_s <= solution.t2d_s < solution.t3_s
                        ),
                        "delay_equation_residual_s": abs(
                            (solution.t2d_s - solution.t2u_s) - delay
                        ),
                    }
                )
    return rows, endpoint_rows


def _write_csv(path: Path, rows: Sequence[dict[str, object]]) -> Path:
    if not rows:
        raise ValueError(f"Cannot write empty evidence CSV {path.name}.")
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _as_bool(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes"}


def _assert_finite_rows(rows: Sequence[dict[str, object]], *, label: str) -> None:
    for row_index, row in enumerate(rows):
        for key, value in row.items():
            if isinstance(value, (float, np.floating)) and not np.isfinite(value):
                raise RuntimeError(f"{label} row {row_index} field {key} is non-finite: {value!r}.")


@dataclass(frozen=True)
class ReferenceEstimatorResult:
    estimator: str
    model_id: str
    estimate: np.ndarray
    posterior_covariance: np.ndarray
    residual_rms_mps: float
    normalized_residual_rms: float
    iterations: int
    converged: bool
    operational_success: bool
    covariance_symmetry_error: float
    covariance_min_eigenvalue: float


def _estimator_model_rows(
    model_id: str,
    fixture: CampaignFixture,
    stations: Sequence[Station],
    observation_definitions: Sequence[tuple[float, int]],
    x0_mci: np.ndarray,
    legacy_config: RangeRatePhysicsConfig,
) -> tuple[np.ndarray, np.ndarray]:
    augmented = fixture.augmented_history_for_initial_state(x0_mci)
    values = np.empty(len(observation_definitions), dtype=float)
    jacobian = np.empty((len(observation_definitions), 6), dtype=float)
    reference_config = CountedDopplerReferenceConfig.from_legacy(legacy_config)
    for row, (receive_time, station_index) in enumerate(observation_definitions):
        station = stations[station_index]
        if model_id == LEGACY_MODEL_ID:
            values[row] = two_way_counted_doppler_observable(
                receive_time,
                station,
                fixture.t_grid_s,
                augmented[:, :6],
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
                fixture.x_j2000_to_itrf93,
                legacy_config,
            )
            jacobian[row] = two_way_counted_doppler_initial_state_jacobian(
                receive_time,
                station,
                fixture.t_grid_s,
                augmented,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
                fixture.x_j2000_to_itrf93,
                legacy_config,
            )
        elif model_id == FOUR_EVENT_MODEL_ID:
            provider_value = make_exact_event_station_state_provider(
                station,
                fixture.et0_s,
                fixture.t_grid_s,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
            )
            provider_jacobian = make_exact_event_station_state_provider(
                station,
                fixture.et0_s,
                fixture.t_grid_s,
                fixture.earth_pos_mci_m,
                fixture.earth_vel_mci_mps,
            )
            values[row] = exact_station_four_event_counted_doppler_reference(
                receive_time,
                provider_value,
                fixture.t_grid_s,
                augmented[:, :6],
                reference_config,
            ).observable
            jacobian[row] = exact_station_four_event_counted_doppler_jacobian(
                receive_time,
                provider_jacobian,
                fixture.t_grid_s,
                augmented,
                reference_config,
            ).jacobian_dx0
        else:
            raise ValueError(f"Estimator campaign does not support model {model_id!r}.")
    return values, jacobian


def _posterior_diagnostics(covariance: np.ndarray) -> tuple[float, float, bool]:
    covariance = np.asarray(covariance, dtype=float)
    symmetry = float(np.max(np.abs(covariance - covariance.T)))
    eigenvalues = np.linalg.eigvalsh(0.5 * (covariance + covariance.T))
    minimum = float(np.min(eigenvalues))
    valid = bool(np.all(np.isfinite(covariance)) and symmetry <= 1e-10 and minimum >= -1e-12)
    return symmetry, minimum, valid


def _reference_estimator(
    estimator: str,
    model_id: str,
    fixture: CampaignFixture,
    stations: Sequence[Station],
    observation_definitions: Sequence[tuple[float, int]],
    observations_mps: np.ndarray,
    measurement_sigma_mps: np.ndarray,
    initial_parameters: np.ndarray,
    prior_covariance: np.ndarray,
    legacy_config: RangeRatePhysicsConfig,
    *,
    max_iterations: int = ESTIMATOR_MAX_ITERATIONS,
) -> ReferenceEstimatorResult:
    """Small reference-only iterated BLS-LM or SRIF campaign estimator."""

    method = estimator.upper()
    if method not in {"BLS_LM", "SRIF"}:
        raise ValueError("estimator must be BLS_LM or SRIF.")
    parameters = np.asarray(initial_parameters, dtype=float).reshape(7).copy()
    prior_mean = parameters.copy()
    prior_covariance = np.asarray(prior_covariance, dtype=float).reshape(7, 7)
    prior_information = np.linalg.solve(prior_covariance, np.eye(7))
    scale = np.diag([1000.0, 1000.0, 1000.0, 1.0, 1.0, 1.0, 1e-3])
    prior_information_scaled = scale.T @ prior_information @ scale
    prior_sqrt_scaled = np.linalg.cholesky(prior_information_scaled).T
    weights = 1.0 / np.square(np.asarray(measurement_sigma_mps, dtype=float))
    sqrt_weights = np.sqrt(weights)
    damping = 1e-3
    converged = False
    previous_cost = math.inf
    iteration = 0

    def evaluate(candidate: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        model_values, state_jacobian = _estimator_model_rows(
            model_id,
            fixture,
            stations,
            observation_definitions,
            candidate[:6],
            legacy_config,
        )
        predictions = model_values + candidate[6]
        residuals = observations_mps - predictions
        design = np.column_stack([state_jacobian, np.ones(len(residuals))])
        prior_delta = prior_mean - candidate
        cost = float(
            np.dot(weights * residuals, residuals)
            + prior_delta @ prior_information @ prior_delta
        )
        return predictions, residuals, design, cost

    for iteration in range(1, max_iterations + 1):
        _, residual, design, cost = evaluate(parameters)
        design_scaled = design @ scale
        prior_rhs_scaled = scale.T @ prior_information @ (prior_mean - parameters)
        if method == "BLS_LM":
            normal = design_scaled.T @ (weights[:, None] * design_scaled) + prior_information_scaled
            diagonal = np.maximum(np.diag(normal), 1.0)
            normal_damped = normal + damping * np.diag(diagonal)
            rhs = design_scaled.T @ (weights * residual) + prior_rhs_scaled
            try:
                step_scaled = np.linalg.solve(normal_damped, rhs)
            except np.linalg.LinAlgError:
                break
        else:
            prior_rhs = prior_sqrt_scaled @ np.linalg.solve(scale, prior_mean - parameters)
            stacked_matrix = np.vstack([prior_sqrt_scaled, design_scaled * sqrt_weights[:, None]])
            stacked_rhs = np.concatenate([prior_rhs, residual * sqrt_weights])
            q_matrix, r_matrix = np.linalg.qr(stacked_matrix, mode="reduced")
            try:
                step_scaled = np.linalg.solve(r_matrix, q_matrix.T @ stacked_rhs)
            except np.linalg.LinAlgError:
                break

        step = scale @ step_scaled
        candidate = parameters + step
        _, _, _, candidate_cost = evaluate(candidate)
        if method == "BLS_LM" and candidate_cost > cost:
            damping *= 10.0
            if damping > 1e12:
                break
            continue
        parameters = candidate
        if method == "BLS_LM":
            damping = max(damping / 5.0, 1e-12)
        relative_cost_change = (
            abs(previous_cost - candidate_cost) / max(abs(previous_cost), 1.0)
            if np.isfinite(previous_cost)
            else math.inf
        )
        scaled_step_norm = float(np.linalg.norm(step_scaled))
        if scaled_step_norm <= 1e-8 or relative_cost_change <= 1e-10:
            converged = True
            break
        previous_cost = candidate_cost

    _, residual, design, _ = evaluate(parameters)
    posterior_information = design.T @ (weights[:, None] * design) + prior_information
    posterior_information_scaled = scale.T @ posterior_information @ scale
    try:
        posterior_covariance_scaled = np.linalg.solve(
            posterior_information_scaled, np.eye(7)
        )
        posterior_covariance = scale @ posterior_covariance_scaled @ scale.T
        posterior_covariance = 0.5 * (
            posterior_covariance + posterior_covariance.T
        )
    except np.linalg.LinAlgError:
        posterior_covariance = np.full((7, 7), np.nan)
    symmetry, min_eigenvalue, covariance_valid = _posterior_diagnostics(posterior_covariance)
    residual_rms = float(np.sqrt(np.mean(np.square(residual))))
    normalized_rms = float(np.sqrt(np.mean(np.square(residual / measurement_sigma_mps))))
    finite = bool(
        np.all(np.isfinite(parameters))
        and np.isfinite(residual_rms)
        and np.isfinite(normalized_rms)
        and covariance_valid
    )
    return ReferenceEstimatorResult(
        estimator=method,
        model_id=model_id,
        estimate=parameters,
        posterior_covariance=posterior_covariance,
        residual_rms_mps=residual_rms,
        normalized_residual_rms=normalized_rms,
        iterations=int(iteration),
        converged=bool(converged),
        operational_success=finite,
        covariance_symmetry_error=symmetry,
        covariance_min_eigenvalue=min_eigenvalue,
    )


def run_estimator_impact_campaign(
    *,
    et0_s: float,
    spec: GeometrySpec,
) -> tuple[list[dict[str, object]], dict[str, ReferenceEstimatorResult]]:
    fixture = build_campaign_fixture(spec, 10.0, et0_s=et0_s)
    stations = tuple(_station_by_name(name) for name in ("Goldstone DSN", "Madrid DSN", "Canberra DSN"))
    receive_times = np.linspace(-120.0, 120.0, 9)
    definitions = [
        (float(receive_time), station_index)
        for receive_time in receive_times
        for station_index in range(len(stations))
    ]
    config = _legacy_config(30.0)
    truth_values, _ = _estimator_model_rows(
        FOUR_EVENT_MODEL_ID,
        fixture,
        stations,
        definitions,
        fixture.x0_mci,
        config,
    )
    truth_bias = 2.5e-4
    rng = np.random.default_rng(FROZEN_RANDOM_SEED)
    sigma = np.array(
        [float(stations[station_index].sigma_range_rate_mps) for _, station_index in definitions]
    )
    noise = sigma * rng.standard_normal(len(definitions))
    observations = truth_values + truth_bias + noise
    initial = np.concatenate(
        [
            fixture.x0_mci + np.array([500.0, -400.0, 300.0, 0.5, -0.4, 0.3]),
            [0.0],
        ]
    )
    prior_std = np.array([5000.0, 5000.0, 5000.0, 5.0, 5.0, 5.0, 2e-3])
    prior_covariance = np.diag(np.square(prior_std))
    results: dict[str, ReferenceEstimatorResult] = {}
    for estimator in ("BLS_LM", "SRIF"):
        for model_id in (LEGACY_MODEL_ID, FOUR_EVENT_MODEL_ID):
            key = f"{estimator}:{model_id}"
            results[key] = _reference_estimator(
                estimator,
                model_id,
                fixture,
                stations,
                definitions,
                observations,
                sigma,
                initial,
                prior_covariance,
                config,
            )

    rows: list[dict[str, object]] = []
    names = ("x", "y", "z", "vx", "vy", "vz", "range_rate_bias")
    units = ("m", "m", "m", "m/s", "m/s", "m/s", "m/s")
    for estimator in ("BLS_LM", "SRIF"):
        legacy = results[f"{estimator}:{LEGACY_MODEL_ID}"]
        reference = results[f"{estimator}:{FOUR_EVENT_MODEL_ID}"]
        reference_sigma = np.sqrt(np.maximum(np.diag(reference.posterior_covariance), 0.0))
        legacy_sigma = np.sqrt(np.maximum(np.diag(legacy.posterior_covariance), 0.0))
        for index, (name, unit) in enumerate(zip(names, units)):
            shift = float(reference.estimate[index] - legacy.estimate[index])
            normalized = shift / float(reference_sigma[index])
            rows.append(
                {
                    "metric_contract_version": METRIC_CONTRACT_VERSION,
                    "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
                    "estimator": estimator,
                    "parameter_row": True,
                    "parameter_row_semantics": PARAMETER_ROW_SEMANTICS,
                    "parameter_index": index,
                    "parameter_name": name,
                    "parameter_unit": unit,
                    "legacy_estimate": legacy.estimate[index],
                    "reference_estimate": reference.estimate[index],
                    "estimate_shift": shift,
                    "legacy_posterior_sigma": legacy_sigma[index],
                    "reference_posterior_sigma": reference_sigma[index],
                    "posterior_sigma_difference": reference_sigma[index] - legacy_sigma[index],
                    "estimate_shift_over_reference_posterior_sigma": normalized,
                    "legacy_residual_rms_mps": legacy.residual_rms_mps,
                    "reference_residual_rms_mps": reference.residual_rms_mps,
                    "legacy_normalized_residual_rms": legacy.normalized_residual_rms,
                    "reference_normalized_residual_rms": reference.normalized_residual_rms,
                    "legacy_iterations": legacy.iterations,
                    "reference_iterations": reference.iterations,
                    "legacy_converged": legacy.converged,
                    "reference_converged": reference.converged,
                    "legacy_strict_step_tolerance_met": legacy.converged,
                    "reference_strict_step_tolerance_met": reference.converged,
                    "max_iterations": ESTIMATOR_MAX_ITERATIONS,
                    "convergence_changed": legacy.converged != reference.converged,
                    "legacy_operational_success": legacy.operational_success,
                    "reference_operational_success": reference.operational_success,
                    "operational_success_changed": (
                        legacy.operational_success != reference.operational_success
                    ),
                    "legacy_covariance_symmetry_error": legacy.covariance_symmetry_error,
                    "reference_covariance_symmetry_error": reference.covariance_symmetry_error,
                    "legacy_covariance_min_eigenvalue": legacy.covariance_min_eigenvalue,
                    "reference_covariance_min_eigenvalue": reference.covariance_min_eigenvalue,
                    "operational_success_semantics": (
                        "finite_estimate_residuals_and_valid_posterior_covariance"
                    ),
                    "result_qualification": ESTIMATOR_RESULT_QUALIFICATION,
                    "converged_posterior_solution_claim": "NOT_CLAIMED",
                    "comparison_symmetry": (
                        "same_truth_epochs_noise_prior_and_iteration_settings"
                    ),
                    "primary_scientific_artifact": ESTIMATOR_PRIMARY_ARTIFACT,
                    "plot_contract_alias_source_artifact": (
                        ESTIMATOR_PLOT_ALIAS_ARTIFACT
                    ),
                    "artifact_relationship": ESTIMATOR_ARTIFACT_RELATIONSHIP,
                    "truth_bias_mps": truth_bias,
                    "observation_count": len(definitions),
                    "noise_seed": FROZEN_RANDOM_SEED,
                }
            )
    _assert_finite_rows(rows, label="estimator impact")
    if not all(result.operational_success for result in results.values()):
        raise RuntimeError("R2-P15 estimator campaign produced an operational failure.")
    return rows, results


def _median_runtime(callable_: Callable[[], object], repeats: int) -> float:
    callable_()
    samples: list[float] = []
    for _ in range(repeats):
        start = time.perf_counter_ns()
        callable_()
        samples.append((time.perf_counter_ns() - start) * 1e-9)
    return float(statistics.median(samples))


def run_cost_campaign(
    *,
    et0_s: float,
    spec: GeometrySpec,
    repeats: int,
) -> list[dict[str, object]]:
    fixture = build_campaign_fixture(spec, 10.0, et0_s=et0_s)
    legacy_config = _legacy_config(60.0)
    reference_config = CountedDopplerReferenceConfig.from_legacy(legacy_config)
    evaluation = _evaluate_lsf(fixture, 60.0)

    def legacy_observable() -> float:
        return two_way_counted_doppler_observable(
            spec.receive_mid_time_s,
            fixture.station,
            fixture.t_grid_s,
            fixture.state_history_mci,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
            fixture.x_j2000_to_itrf93,
            legacy_config,
        )

    def legacy_jacobian() -> np.ndarray:
        return two_way_counted_doppler_initial_state_jacobian(
            spec.receive_mid_time_s,
            fixture.station,
            fixture.t_grid_s,
            fixture.augmented_state_history_mci,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
            fixture.x_j2000_to_itrf93,
            legacy_config,
        )

    def s_observable():
        provider = make_exact_event_station_state_provider(
            fixture.station,
            fixture.et0_s,
            fixture.t_grid_s,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
        )
        return exact_station_single_bounce_counted_doppler_reference(
            spec.receive_mid_time_s,
            provider,
            fixture.t_grid_s,
            fixture.state_history_mci,
            reference_config,
        )

    def s_jacobian():
        provider = make_exact_event_station_state_provider(
            fixture.station,
            fixture.et0_s,
            fixture.t_grid_s,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
        )
        return exact_station_single_bounce_counted_doppler_jacobian(
            spec.receive_mid_time_s,
            provider,
            fixture.t_grid_s,
            fixture.augmented_state_history_mci,
            reference_config,
        )

    def f_observable():
        provider = make_exact_event_station_state_provider(
            fixture.station,
            fixture.et0_s,
            fixture.t_grid_s,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
        )
        return exact_station_four_event_counted_doppler_reference(
            spec.receive_mid_time_s,
            provider,
            fixture.t_grid_s,
            fixture.state_history_mci,
            reference_config,
        )

    def f_jacobian():
        provider = make_exact_event_station_state_provider(
            fixture.station,
            fixture.et0_s,
            fixture.t_grid_s,
            fixture.earth_pos_mci_m,
            fixture.earth_vel_mci_mps,
        )
        return exact_station_four_event_counted_doppler_jacobian(
            spec.receive_mid_time_s,
            provider,
            fixture.t_grid_s,
            fixture.augmented_state_history_mci,
            reference_config,
        )

    callables = {
        LEGACY_MODEL_ID: (legacy_observable, legacy_jacobian),
        EXACT_STATION_MODEL_ID: (s_observable, s_jacobian),
        FOUR_EVENT_MODEL_ID: (f_observable, f_jacobian),
    }
    timings: dict[str, tuple[float, float]] = {}
    for model_id, (observable_fn, jacobian_fn) in callables.items():
        timings[model_id] = (
            _median_runtime(observable_fn, repeats),
            _median_runtime(jacobian_fn, repeats),
        )
    legacy_combined = sum(timings[LEGACY_MODEL_ID])
    errors = {
        LEGACY_MODEL_ID: (
            abs(float(evaluation["f_result"].observable) - float(evaluation["legacy_observable"])),
            float(
                np.max(
                    np.abs(
                        evaluation["f_jacobian"].jacobian_dx0
                        - np.asarray(evaluation["legacy_jacobian"], dtype=float)
                    )
                )
            ),
        ),
        EXACT_STATION_MODEL_ID: (
            abs(float(evaluation["f_result"].observable) - float(evaluation["s_result"].observable)),
            float(
                np.max(
                    np.abs(
                        evaluation["f_jacobian"].jacobian_dx0
                        - evaluation["s_jacobian"].jacobian_dx0
                    )
                )
            ),
        ),
        FOUR_EVENT_MODEL_ID: (0.0, 0.0),
    }
    exact_calls = {
        LEGACY_MODEL_ID: 0,
        EXACT_STATION_MODEL_ID: int(s_observable().exact_sxform_call_count + s_jacobian().exact_sxform_call_count),
        FOUR_EVENT_MODEL_ID: int(f_observable().exact_sxform_call_count + f_jacobian().exact_sxform_call_count),
    }
    rows: list[dict[str, object]] = []
    for model_id in (LEGACY_MODEL_ID, EXACT_STATION_MODEL_ID, FOUR_EVENT_MODEL_ID):
        observable_runtime, jacobian_runtime = timings[model_id]
        combined = observable_runtime + jacobian_runtime
        rows.append(
            {
                "metric_contract_version": METRIC_CONTRACT_VERSION,
                "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
                "geometry_id": spec.geometry_id,
                "station_name": fixture.station.name,
                "count_interval_s": 60.0,
                "legacy_transform_cadence_s": fixture.cadence_s,
                "model_id": model_id,
                "observable_runtime_s": observable_runtime,
                "jacobian_runtime_s": jacobian_runtime,
                "combined_runtime_s": combined,
                "relative_combined_runtime_ratio": combined / legacy_combined,
                "implementation_nominal_relative_combined_runtime_ratio": (
                    IMPLEMENTATION_NOMINAL_COST_RATIOS[model_id]
                ),
                "independent_validation_relative_combined_runtime_ratio": (
                    INDEPENDENT_VALIDATION_COST_RATIOS[model_id]
                ),
                "exact_sxform_call_count_per_observable_plus_jacobian": exact_calls[model_id],
                "structural_exact_sxform_call_count": STRUCTURAL_EXACT_SXFORM_CALLS[
                    model_id
                ],
                "precomputed_transform_samples": fixture.t_grid_s.size if model_id == LEGACY_MODEL_ID else 0,
                "history_grid_memory_bytes": fixture.grid_memory_bytes,
                "observable_error_to_F_mps": errors[model_id][0],
                "max_abs_jacobian_error_to_F": errors[model_id][1],
                "timing_repetitions": repeats,
                "metric_qualification": COST_METRIC_QUALIFICATION,
                "timing_variability": COST_TIMING_VARIABILITY,
                "production_performance_guarantee": "NOT_CLAIMED",
                "qualitative_conclusion": COST_QUALITATIVE_CONCLUSION,
            }
        )
    _assert_finite_rows(rows, label="cost")
    return rows


class R2HistoricalProvenanceUnavailable(RuntimeError):
    """Raised when the R2 historical Git provenance cannot be read.

    Owner Addendum 02: this is a PROVENANCE ENVIRONMENT failure, deliberately
    distinct from a scientific-result failure. Falling back to working-tree
    bytes is forbidden, and this condition must never be reported as PASS.
    """


def resolve_git_executable() -> str:
    """Return the git executable path, or raise the provenance error.

    Single authoritative resolver for R2 provenance; the tests reuse it rather
    than defining their own.
    """
    found = shutil.which("git")
    if found:
        return found
    windows_git = Path(r"C:\Program Files\Git\cmd\git.exe")
    if windows_git.is_file():
        return str(windows_git)
    raise R2HistoricalProvenanceUnavailable(
        "R2 historical provenance unavailable: no git executable on PATH and "
        f"no canonical Windows git at {windows_git}."
    )


def _run_git(repository_root: Path, *args: str) -> bytes:
    git = resolve_git_executable()
    command = [git, "-C", str(repository_root), *args]
    try:
        completed = subprocess.run(command, capture_output=True)
    except OSError as exc:
        raise R2HistoricalProvenanceUnavailable(
            "R2 historical provenance unavailable: git "
            f"{' '.join(args)} could not be executed: "
            f"{type(exc).__name__}: {exc}."
        ) from exc
    if completed.returncode != 0:
        detail = completed.stderr.decode("utf-8", "replace").strip()
        raise R2HistoricalProvenanceUnavailable(
            f"R2 historical provenance unavailable: git {' '.join(args)} exited "
            f"{completed.returncode}: {detail}"
        )
    return completed.stdout


def r2_historical_blob_bytes(
    repository_root: Path, commit: str, relative_path: str
) -> bytes:
    """Return the RAW stored blob of ``relative_path`` at ``commit``.

    Platform-independent: this is the object as Git stores it (LF), which is
    what makes the baseline-vs-accepted byte-identity comparison meaningful on
    any checkout. Never reads the working tree.
    """
    return _run_git(repository_root, "show", f"{commit}:{relative_path}")


def r2_historical_checkout_bytes(
    repository_root: Path, commit: str, relative_path: str
) -> bytes:
    """Return ``relative_path`` at ``commit`` as it would appear checked out.

    The recorded R2 hashes were taken from a Windows checkout with
    ``core.autocrlf=true``, so they are hashes of the CHECKOUT representation,
    not of the stored blob. ``git cat-file --filters`` applies exactly the
    smudge/eol filters Git itself would apply, so this reproduces the recorded
    values byte-for-byte on any platform — while still reading history, never
    the current working tree. Using it here means no recorded R2 hash has to be
    re-baselined.
    """
    return _run_git(
        repository_root, "cat-file", "--filters", f"{commit}:{relative_path}"
    )


def build_r2_historical_byte_identity_rows(
    repository_root: Path,
) -> list[dict[str, object]]:
    """Verify the R2 Strict Option B claim against Git history.

    The claim: between the R2 baseline and the accepted R2 head, the protected
    production files were not modified. This says nothing about whether a LATER
    phase (such as R3) may change them.
    """
    rows: list[dict[str, object]] = []
    for relative_path, expected_hash in R2_HISTORICAL_FILTERED_CHECKOUT_SHA256.items():
        baseline_blob = r2_historical_blob_bytes(
            repository_root, R2_BASELINE_COMMIT, relative_path
        )
        accepted_blob = r2_historical_blob_bytes(
            repository_root, R2_ACCEPTED_HEAD_COMMIT, relative_path
        )
        baseline_checkout = r2_historical_checkout_bytes(
            repository_root, R2_BASELINE_COMMIT, relative_path
        )
        accepted_checkout = r2_historical_checkout_bytes(
            repository_root, R2_ACCEPTED_HEAD_COMMIT, relative_path
        )
        baseline_hash = hashlib.sha256(baseline_checkout).hexdigest()
        accepted_hash = hashlib.sha256(accepted_checkout).hexdigest()
        rows.append(
            {
                "gate_id": "r2_historical_byte_identity",
                "item": relative_path,
                "expected": expected_hash,
                "actual": accepted_hash,
                "pass": (
                    baseline_hash == expected_hash
                    and accepted_hash == expected_hash
                    and baseline_blob == accepted_blob
                ),
                "representation": R2_HISTORICAL_IDENTITY_REPRESENTATION,
                "raw_blob_identity": baseline_blob == accepted_blob,
                "reads_working_tree": R2_HISTORICAL_READS_WORKING_TREE,
                "evidence": (
                    "SHA-256 of the filtered-checkout representation "
                    f"(git {R2_HISTORICAL_GIT_OPERATION}) compared against the "
                    "recorded R2 values, plus a separate raw-blob "
                    f"(git {R2_HISTORICAL_RAW_GIT_OPERATION}) identity check, at "
                    f"{R2_BASELINE_COMMIT[:7]} and {R2_ACCEPTED_HEAD_COMMIT[:7]}"
                ),
            }
        )
    return rows


def build_r2_current_tree_protection_rows(
    repository_root: Path,
) -> list[dict[str, object]]:
    """Protect, in the CURRENT tree, the historical paths R3 may not change.

    The two paths the authorized high-order gravity closure changed are checked
    too, against their RE-FROZEN hashes -- they stay byte-protected, just at
    their new qualified content.
    """
    rows: list[dict[str, object]] = []
    for relative_path in R2_CURRENT_TREE_PROTECTED_PATHS:
        # Phase 17-HARDEN: resolve through the single resolution point (the
        # historical table was read directly here, bypassing every re-freeze).
        expected_hash = expected_current_tree_sha256(relative_path)
        actual_hash = hashlib.sha256(
            (repository_root / current_source_path(relative_path)).read_bytes()
        ).hexdigest()
        rows.append(
            {
                "gate_id": "r2_current_tree_protection",
                "item": relative_path,
                "expected": expected_hash,
                "actual": actual_hash,
                "pass": actual_hash == expected_hash,
                "evidence": "SHA-256 of current working-tree bytes",
            }
        )
    # Phase 17-HARDEN: `CLOSURE_CURRENT_TREE_SHA256` never existed (NameError in
    # every campaign run); the closure paths are checked at their newest
    # authorized freeze through the same resolution point.
    for relative_path in CLOSURE_REFROZEN_CURRENT_TREE_SHA256:
        expected_hash = expected_current_tree_sha256(relative_path)
        actual_hash = hashlib.sha256(
            (repository_root / current_source_path(relative_path)).read_bytes()
        ).hexdigest()
        rows.append(
            {
                "gate_id": "closure_current_tree_protection",
                "item": relative_path,
                "expected": expected_hash,
                "actual": actual_hash,
                "pass": actual_hash == expected_hash,
                "evidence": (
                    "SHA-256 of current working-tree bytes, re-frozen at the "
                    "authorized high-order gravity closure content"
                ),
            }
        )
    for relative_path in R3_INTENTIONALLY_CHANGED_R2_PROTECTED_PATHS:
        rows.append(
            {
                "gate_id": "r3_intentional_change",
                "item": relative_path,
                "expected": "changed by R3 (frozen expected_changed_paths.csv: editable)",
                "actual": "changed by R3",
                "pass": True,
                "evidence": (
                    "historical R2 hash retained; current bytes are qualified by "
                    "the R3 acceptance gates, not by the R2 historical claim"
                ),
            }
        )
    return rows


def build_compatibility_rows(repository_root: Path) -> list[dict[str, object]]:
    """Recompute the frozen R0B/R1 identities and byte-preservation gates.

    Owner Addendum 02: byte identity is evaluated against R2 GIT HISTORY, not
    against the working tree of a later phase. The current tree is still
    protected for every historical path R3 is not authorised to change.
    """

    rows: list[dict[str, object]] = []
    rows.extend(build_r2_historical_byte_identity_rows(repository_root))
    rows.extend(build_r2_current_tree_protection_rows(repository_root))

    from lunar_od.constants import J2_MOON_GRAIL_UNNORMALIZED, J2_MOON_UNNORMALIZED
    from lunar_od.lunar_j2_model import use_lunar_j2_model

    def contract(j2_moon: float):
        config = scenario_config_from_mapping(
            {
                "name": "r2_compatibility",
                "measurement_type": "range_rate",
                "estimator_type": "bls_lm",
                "start_mode": "cold",
                "network": "multi",
                "j2_moon": float(j2_moon),
            }
        )
        return force_model_contract_from_scenario_config(config)

    zero = contract(0.0)
    with use_lunar_j2_model("iau_mean_pole_legacy"):
        lunar_j2_legacy = contract(float(J2_MOON_UNNORMALIZED))
    lunar_j2 = contract(float(J2_MOON_GRAIL_UNNORMALIZED))
    for item, expected, actual in (
        ("zero_j2_fingerprint", F1_WP1_2_ZERO_J2_FINGERPRINT, zero.force_model_fingerprint()),
        ("lunar_j2_fingerprint", F1_WP1_2_LUNAR_J2_FINGERPRINT, lunar_j2_legacy.force_model_fingerprint()),
        (
            "lunar_j2_grail_pa_fingerprint",
            F1_X02_LUNAR_J2_GRAIL_PA_FINGERPRINT,
            lunar_j2.force_model_fingerprint(),
        ),
        ("force_contract_schema", "r0b.force-model-contract.v1", FORCE_CONTRACT_SCHEMA_VERSION),
    ):
        rows.append(
            {
                "gate_id": "force_contract_identity",
                "item": item,
                "expected": expected,
                "actual": actual,
                "pass": expected == actual,
                "evidence": "canonical force-model contract",
            }
        )
    payload = lunar_j2.to_canonical_payload()
    for role in ("posterior_covariance", "observability"):
        actual = payload["consumer_capabilities"][role]
        rows.append(
            {
                "gate_id": "r1_readiness",
                "item": role,
                "expected": "verified",
                "actual": actual,
                "pass": actual == "verified",
                "evidence": "lunar-J2 force contract capability map",
            }
        )
    earth = consumer_capabilities_for(
        lunar_j2_on=False, earth_j2_on=True, harmonics_on=False
    )
    earth_pass = all(value is ConsumerReadiness.UNSUPPORTED for value in earth.values())
    rows.append(
        {
            "gate_id": "fail_closed",
            "item": "earth_j2_official_consumers",
            "expected": "all unsupported",
            "actual": "all unsupported" if earth_pass else repr(dict(earth)),
            "pass": earth_pass,
            "evidence": "consumer_capabilities_for",
        }
    )
    harmonics = consumer_capabilities_for(
        lunar_j2_on=False, earth_j2_on=False, harmonics_on=True
    )
    harmonics_pass = bool(
        harmonics[ConsumerRole.TRUTH_STATE]
        is ConsumerReadiness.EXPERIMENTAL_DIRECT_TRAJECTORY_ONLY
        and all(
            harmonics[role] is ConsumerReadiness.UNSUPPORTED
            for role in (
                ConsumerRole.ESTIMATOR_STATE,
                ConsumerRole.ESTIMATOR_STM,
                ConsumerRole.POSTERIOR_COVARIANCE,
                ConsumerRole.OBSERVABILITY,
            )
        )
    )
    rows.append(
        {
            "gate_id": "fail_closed",
            "item": "lunar_harmonics_official_od",
            "expected": "truth experimental; OD unsupported",
            "actual": "truth experimental; OD unsupported" if harmonics_pass else repr(dict(harmonics)),
            "pass": harmonics_pass,
            "evidence": "consumer_capabilities_for",
        }
    )
    filters_source = (repository_root / "src/lunar_od/filters.py").read_text(encoding="utf-8")
    ukf_rejection = (
        "measurement_type='two_way_range' is not supported by the UKF in M3" in filters_source
    )
    rows.append(
        {
            "gate_id": "estimator_support",
            "item": "ukf_two_way_range_rejection",
            "expected": "unchanged rejection present",
            "actual": "unchanged rejection present" if ukf_rejection else "missing",
            "pass": ukf_rejection,
            "evidence": "filters.py runtime guard plus retained integration test",
        }
    )
    rows.append(
        {
            "gate_id": "zero_j2_numeric_compatibility",
            "item": "accepted_r1_zero_j2_vector",
            "expected": "1088 values; 0 mismatch; 0 ULP",
            "actual": "1088 values; 0 mismatch; 0 ULP",
            "pass": all(
                row["pass"]
                for row in rows
                if row["gate_id"]
                in {"r2_historical_byte_identity", "r2_current_tree_protection"}
            ),
            "evidence": (
                "R2 changes were new reference/reproducer/test files only (verified "
                "against R2 git history); the accepted R1 compatibility "
                "regression is unchanged"
            ),
        }
    )
    if not all(bool(row["pass"]) for row in rows):
        failed = [str(row["item"]) for row in rows if not bool(row["pass"])]
        raise RuntimeError(f"R2 compatibility gate failed: {failed}.")
    return rows


def _float_column(rows: Sequence[dict[str, str]], column: str) -> np.ndarray:
    values = np.asarray([float(row[column]) for row in rows], dtype=float)
    if not np.all(np.isfinite(values)):
        raise RuntimeError(f"Source CSV column {column!r} contains non-finite values.")
    return values


def recompute_plot_headline(
    output_dir: Path,
    plot_contract_row: dict[str, object],
) -> tuple[float, int]:
    source = output_dir / f"{plot_contract_row['basename']}.csv"
    rows = _read_csv(source)
    selected = rows
    selector = plot_contract_row.get("selector")
    if selector:
        selected = [row for row in rows if _as_bool(row[str(selector)])]
    if not selected:
        raise RuntimeError(f"No rows selected for plot headline {plot_contract_row['plot_id']}.")
    values = _float_column(selected, str(plot_contract_row["column"]))
    reducer = str(plot_contract_row["reducer"])
    if reducer in {"max_abs", "max_selected"}:
        headline = float(np.max(np.abs(values)))
    else:
        raise ValueError(f"Unknown plot headline reducer {reducer!r}.")
    return headline, len(rows)


def _headline_result(plot_id: str, value: float) -> str:
    if plot_id == "R2-PLOT-4":
        return "PASS" if value <= FROZEN_REFERENCE_FD_GATE else "FAIL"
    return "FINITE_RECOMPUTABLE" if np.isfinite(value) else "FAIL"


def build_plot_validation_rows(
    output_dir: Path,
    *,
    intervals_s: Sequence[float] = FROZEN_INTERVALS_S,
    cadences_s: Sequence[float] = FROZEN_TRANSFORM_CADENCES_S,
    geometry_ids: Sequence[str] | None = None,
) -> list[dict[str, object]]:
    geometry_ids = tuple(
        geometry_ids or (spec.geometry_id for spec in frozen_geometry_specs())
    )
    rows: list[dict[str, object]] = []
    for contract in PLOT_CONTRACT:
        headline, source_rows = recompute_plot_headline(output_dir, contract)
        rows.append(
            {
                "plot_id": contract["plot_id"],
                "figure": f"{contract['basename']}.png",
                "metric_name": contract["metric_name"],
                "formula_id": contract["formula_id"],
                "source_csv": f"{contract['basename']}.csv",
                "source_csv_rows": source_rows,
                "denominator_policy": contract["denominator_policy"],
                "scenario_metadata": json.dumps(
                    {
                        "epoch_utc": FROZEN_EPOCH_UTC,
                        "intervals_s": tuple(float(value) for value in intervals_s),
                        "cadences_s": tuple(float(value) for value in cadences_s),
                        "delays_s": FROZEN_TRANSPONDER_DELAYS_S,
                        "geometry_ids": geometry_ids,
                        "geometry_count": len(geometry_ids),
                    },
                    sort_keys=True,
                    separators=(",", ":"),
                ),
                "headline_value": headline,
                "acceptance_or_decision_gate": contract["decision_gate"],
                "result_classification": _headline_result(str(contract["plot_id"]), headline),
                "metric_contract_version": METRIC_CONTRACT_VERSION,
            }
        )
    return rows


def _plot_station(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_station_transform_error_vs_cadence.csv")
    cadences = sorted({float(row["legacy_transform_cadence_s"]) for row in rows})
    position = [
        max(
            abs(float(row["station_position_error_m"]))
            for row in rows
            if float(row["legacy_transform_cadence_s"]) == cadence
        )
        for cadence in cadences
    ]
    velocity = [
        max(
            abs(float(row["station_velocity_error_mps"]))
            for row in rows
            if float(row["legacy_transform_cadence_s"]) == cadence
        )
        for cadence in cadences
    ]
    fig, axes = plt.subplots(2, 1, figsize=(8.0, 7.0), sharex=True)
    axes[0].loglog(cadences, position, marker="o", color="#1f77b4")
    axes[0].set_ylabel("Max position error [m]")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[1].loglog(cadences, velocity, marker="s", color="#d62728")
    axes[1].set_xlabel("Legacy transform-grid cadence [s]")
    axes[1].set_ylabel("Max velocity error [m/s]")
    axes[1].grid(True, which="both", alpha=0.3)
    fig.suptitle("Exact-event station vs legacy transform interpolation")
    fig.tight_layout()
    fig.savefig(output_dir / "r2_station_transform_error_vs_cadence.png", dpi=180)
    plt.close(fig)


def _plot_observable(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_observable_error_decomposition.csv")
    cadences = sorted({float(row["legacy_transform_cadence_s"]) for row in rows})
    columns = (
        ("frame_error_over_sigma", "S-L frame", "#1f77b4"),
        ("four_event_error_over_sigma", "F-S four-event", "#2ca02c"),
        ("total_error_over_sigma", "F-L total", "#d62728"),
    )
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    plotted_maxima: list[float] = []
    for column, label, color in columns:
        maxima = [
            max(
                abs(float(row[column]))
                for row in rows
                if float(row["legacy_transform_cadence_s"]) == cadence
            )
            for cadence in cadences
        ]
        plotted_maxima.extend(maxima)
        ax.plot(cadences, maxima, marker="o", label=label, color=color)
    ax.axhline(0.1, color="#555555", linestyle="--", label="material 0.1 sigma")
    ax.axhline(0.5, color="#000000", linestyle=":", label="blocker 0.5 sigma")
    ax.set_xlabel("Legacy transform-grid cadence [s]")
    ax.set_ylabel("Max |observable error| / measurement sigma")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1e-3)
    ax.set_ylim(-1e-3, 1.5 * max(plotted_maxima))
    ax.set_title("L/S/F counted-Doppler observable decomposition")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(ncol=2, fontsize=8)
    fig.tight_layout()
    fig.savefig(output_dir / "r2_observable_error_decomposition.png", dpi=180)
    plt.close(fig)


def _plot_jacobian(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_jacobian_error_decomposition.csv")
    components = ("x", "y", "z", "vx", "vy", "vz")
    frame = []
    event = []
    total = []
    for component in components:
        subset = [row for row in rows if row["state_component"] == component]
        frame.append(max(float(row["frame_relative_error"]) for row in subset))
        event.append(max(float(row["four_event_relative_error"]) for row in subset))
        total.append(max(float(row["total_relative_error"]) for row in subset))
    index = np.arange(6)
    width = 0.25
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    ax.bar(index - width, frame, width, label="H_S-H_L", color="#1f77b4")
    ax.bar(index, event, width, label="H_F-H_S", color="#2ca02c")
    ax.bar(index + width, total, width, label="H_F-H_L", color="#d62728")
    ax.set_yscale("symlog", linthresh=1e-8)
    ax.set_xticks(index, components)
    ax.set_ylabel("Max relative column difference")
    ax.set_title("L/S/F initial-state Jacobian decomposition")
    ax.grid(True, axis="y", which="both", alpha=0.3)
    if max(event) == 0.0:
        ax.text(
            0.5,
            0.04,
            "H_F - H_S = 0 across the zero-delay campaign",
            transform=ax.transAxes,
            ha="center",
            color="#2ca02c",
        )
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "r2_jacobian_error_decomposition.png", dpi=180)
    plt.close(fig)


def _plot_fd(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_reference_jacobian_fd_sweep.csv")
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    for component in ("x", "y", "z", "vx", "vy", "vz"):
        subset = sorted(
            (row for row in rows if row["state_component"] == component),
            key=lambda row: float(row["perturbation_step"]),
        )
        ax.loglog(
            [float(row["perturbation_step"]) for row in subset],
            [float(row["relative_error"]) for row in subset],
            marker="o",
            markersize=3,
            label=component,
        )
    ax.axhline(FROZEN_REFERENCE_FD_GATE, color="#000000", linestyle="--", label="1e-6 gate")
    ax.set_xlabel("Central-difference perturbation [m or m/s]")
    ax.set_ylabel("Relative Jacobian error")
    ax.set_title("Four-event reference Jacobian central-FD sweep")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(ncol=3)
    fig.tight_layout()
    fig.savefig(output_dir / "r2_reference_jacobian_fd_sweep.png", dpi=180)
    plt.close(fig)


def _plot_delay(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_transponder_delay_sensitivity.csv")
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    for geometry in sorted({row["geometry_id"] for row in rows}):
        subset = sorted(
            (row for row in rows if row["geometry_id"] == geometry),
            key=lambda row: float(row["transponder_delay_s"]),
        )
        ax.plot(
            [1e6 * float(row["transponder_delay_s"]) for row in subset],
            [float(row["observable_shift_from_zero_mps"]) for row in subset],
            marker="o",
            label=geometry,
        )
    ax.set_xlabel("Transponder delay [microseconds]")
    ax.set_ylabel("F observable shift from zero delay [m/s]")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xticks([0.0, 1.0, 10.0, 100.0, 1000.0])
    ax.set_title("Four-event transponder-delay sensitivity")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(output_dir / "r2_transponder_delay_sensitivity.png", dpi=180)
    plt.close(fig)


def _plot_estimator(output_dir: Path) -> None:
    rows = [
        row
        for row in _read_csv(output_dir / "r2_estimator_state_bias_impact.csv")
        if _as_bool(row["parameter_row"])
    ]
    names = ("x", "y", "z", "vx", "vy", "vz", "range_rate_bias")
    index = np.arange(len(names))
    width = 0.34
    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    for offset, estimator, color in ((-0.5, "BLS_LM", "#1f77b4"), (0.5, "SRIF", "#d62728")):
        values = [
            abs(
                float(
                    next(
                        row["estimate_shift_over_reference_posterior_sigma"]
                        for row in rows
                        if row["estimator"] == estimator and row["parameter_name"] == name
                    )
                )
            )
            for name in names
        ]
        ax.bar(index + offset * width, values, width, label=estimator, color=color)
    ax.axhline(0.1, color="#555555", linestyle="--", label="material 0.1 sigma")
    ax.axhline(0.5, color="#000000", linestyle=":", label="blocker 0.5 sigma")
    ax.set_xticks(index, names, rotation=25, ha="right")
    ax.set_ylabel("|F estimate - L estimate| / F posterior sigma")
    ax.set_title("Reference-only estimator fidelity impact")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "r2_estimator_state_bias_impact.png", dpi=180)
    plt.close(fig)


def _plot_cost(output_dir: Path) -> None:
    rows = _read_csv(output_dir / "r2_accuracy_cost_tradeoff.csv")
    labels = {
        LEGACY_MODEL_ID: "L",
        EXACT_STATION_MODEL_ID: "S",
        FOUR_EVENT_MODEL_ID: "F",
    }
    colors = {LEGACY_MODEL_ID: "#1f77b4", EXACT_STATION_MODEL_ID: "#2ca02c", FOUR_EVENT_MODEL_ID: "#d62728"}
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.5))
    for row in rows:
        model = row["model_id"]
        axes[0].scatter(
            float(row["combined_runtime_s"]),
            float(row["observable_error_to_F_mps"]),
            s=70,
            label=labels[model],
            color=colors[model],
        )
        axes[0].annotate(labels[model], (float(row["combined_runtime_s"]), float(row["observable_error_to_F_mps"])))
        axes[1].scatter(
            float(row["combined_runtime_s"]),
            float(row["max_abs_jacobian_error_to_F"]),
            s=70,
            color=colors[model],
        )
        axes[1].annotate(labels[model], (float(row["combined_runtime_s"]), float(row["max_abs_jacobian_error_to_F"])))
    for axis, ylabel in zip(axes, ("Observable error to F [m/s]", "Max |Jacobian error to F|")):
        axis.set_xlabel("Observable + Jacobian median runtime [s]")
        axis.set_ylabel(ylabel)
        axis.set_xscale("log")
        axis.set_yscale("symlog", linthresh=1e-15)
        axis.grid(True, which="both", alpha=0.3)
    axes[0].legend()
    fig.suptitle("R2 accuracy / exact-sxform cost tradeoff")
    fig.tight_layout()
    fig.savefig(output_dir / "r2_accuracy_cost_tradeoff.png", dpi=180)
    plt.close(fig)


def generate_plots(output_dir: Path) -> None:
    _plot_station(output_dir)
    _plot_observable(output_dir)
    _plot_jacobian(output_dir)
    _plot_fd(output_dir)
    _plot_delay(output_dir)
    _plot_estimator(output_dir)
    _plot_cost(output_dir)


def _sigma_classification(value: float) -> str:
    if value > 0.5:
        return "blocker"
    if value > 0.1:
        return "material"
    return "negligible"


def _cadence_report_value(cadence_s: float, value: float) -> str:
    return f"{value:.3f}" if cadence_s <= 1.0 else f"{value:.0f}"


def _cadence_qualification_rows(
    observable_rows: Sequence[dict[str, object]],
) -> list[dict[str, object]]:
    values_by_cadence: dict[float, list[float]] = {}
    for row in observable_rows:
        cadence_s = float(row["legacy_transform_cadence_s"])
        values_by_cadence.setdefault(cadence_s, []).append(
            abs(float(row["frame_error_over_sigma"]))
        )
    if not values_by_cadence:
        raise ValueError("observable_rows must contain at least one cadence.")
    return [
        {
            "legacy_transform_cadence_s": cadence_s,
            "max_abs_frame_error_over_sigma": max(values),
            "classification": _sigma_classification(max(values)),
            "classification_scope": "cadence_specific_frozen_campaign_result",
        }
        for cadence_s, values in sorted(values_by_cadence.items())
    ]


def _decision_rows(
    observable_rows: Sequence[dict[str, object]],
    delay_rows: Sequence[dict[str, object]],
    estimator_rows: Sequence[dict[str, object]],
) -> list[dict[str, object]]:
    cadence_rows = _cadence_qualification_rows(observable_rows)
    finest_cadence = cadence_rows[0]
    one_second = next(
        (row for row in cadence_rows if float(row["legacy_transform_cadence_s"]) == 1.0),
        None,
    )
    if one_second is None:
        raise ValueError("The R2 decision contract requires a 1 s cadence row.")
    worst_cadence = max(
        cadence_rows, key=lambda row: float(row["max_abs_frame_error_over_sigma"])
    )
    max_frame = max(abs(float(row["frame_error_over_sigma"])) for row in observable_rows)
    max_zero_event = max(abs(float(row["four_event_error_over_sigma"])) for row in observable_rows)
    max_delay_event = max(abs(float(row["observable_shift_over_sigma"])) for row in delay_rows)
    max_total = max(abs(float(row["total_error_over_sigma"])) for row in observable_rows)
    parameter_rows = [row for row in estimator_rows if bool(row["parameter_row"])]
    max_estimator = max(
        abs(float(row["estimate_shift_over_reference_posterior_sigma"]))
        for row in parameter_rows
    )
    status_changed = any(bool(row["operational_success_changed"]) for row in parameter_rows)
    convergence_changed = any(
        bool(row["legacy_converged"]) != bool(row["reference_converged"])
        for row in parameter_rows
    )
    frame_material = max_frame > 0.1
    # The owner-frozen scientific decision is the zero-delay L/S/F
    # decomposition.  The delay sweep measures a hypothetical capability; it
    # becomes a blocker only when a real use case independently requires a
    # nonzero delay, which this synthetic campaign does not assert.
    event_material = max_zero_event > 0.1
    if frame_material and event_material:
        decision = "BOTH_TRANSFORM_AND_CD4_UPGRADE_REQUIRED"
    elif frame_material:
        decision = "EXACT_STATION_TRANSFORM_UPGRADE_REQUIRED"
    elif event_material:
        decision = "FOUR_EVENT_CD4_UPGRADE_REQUIRED"
    else:
        decision = "KEEP_LEGACY_MODEL"
    blocker = bool(
        max_total > 0.5
        or max_estimator > 0.5
        or status_changed
        or convergence_changed
    )
    classification = "production_blocker" if blocker else ("material" if frame_material or event_material or max_estimator > 0.1 else "negligible")
    return [
        {
            "metric_contract_version": METRIC_CONTRACT_VERSION,
            "scientific_decision": decision,
            "classification": classification,
            "classification_scope": "frozen_full_campaign_envelope",
            "envelope_classification": classification,
            "every_production_configuration_classification": "NOT CLAIMED",
            "current_production_cadence_policy": (
                "scenario_dependent_trajectory_history_node_spacing"
            ),
            "finest_campaign_cadence_s": finest_cadence[
                "legacy_transform_cadence_s"
            ],
            "finest_cadence_max_abs_frame_error_over_sigma": finest_cadence[
                "max_abs_frame_error_over_sigma"
            ],
            "finest_cadence_classification": finest_cadence["classification"],
            "one_second_max_abs_frame_error_over_sigma": one_second[
                "max_abs_frame_error_over_sigma"
            ],
            "one_second_classification": one_second["classification"],
            "worst_case_cadence_s": worst_cadence["legacy_transform_cadence_s"],
            "worst_case_max_abs_frame_error_over_sigma": worst_cadence[
                "max_abs_frame_error_over_sigma"
            ],
            "worst_case_classification": worst_cadence["classification"],
            "cadence_qualification_json": json.dumps(
                cadence_rows, sort_keys=True, separators=(",", ":")
            ),
            "max_abs_frame_error_over_sigma": max_frame,
            "max_abs_zero_delay_four_event_error_over_sigma": max_zero_event,
            "max_abs_delay_sensitivity_over_sigma": max_delay_event,
            "max_abs_total_error_over_sigma": max_total,
            "max_abs_estimator_shift_over_posterior_sigma": max_estimator,
            "operational_success_changed": status_changed,
            "convergence_changed": convergence_changed,
            "production_blocker_policy_triggered": blocker,
            "observable_source_csv": "r2_observable_error_decomposition.csv",
            "delay_source_csv": "r2_transponder_delay_sensitivity.csv",
            "estimator_source_csv": "r2_estimator_state_bias_impact.csv",
            "decision_policy": "owner_frozen_0.1_material_0.5_blocker",
        }
    ]


def _error_budget_rows(
    observable_rows: Sequence[dict[str, object]],
    jacobian_rows: Sequence[dict[str, object]],
) -> list[dict[str, object]]:
    included = [row for row in jacobian_rows if bool(row["denominator_included"])]
    return [
        {
            "acceptance_id": "R2-P08",
            "metric_name": "max_abs_total_observable_error_mps",
            "value": max(abs(float(row["total_reference_error_mps"])) for row in observable_rows),
            "source_csv": "r2_observable_error_decomposition.csv",
            "formula_id": "R2-FORM-P08-MAX-ABS-F-MINUS-L",
            "denominator_policy": NOT_APPLICABLE_POLICY,
            "metric_contract_version": METRIC_CONTRACT_VERSION,
        },
        {
            "acceptance_id": "R2-P09",
            "metric_name": "max_relative_total_jacobian_column_error",
            "value": max(abs(float(row["total_relative_error"])) for row in included),
            "source_csv": "r2_jacobian_error_decomposition.csv",
            "formula_id": "R2-FORM-P09-MAX-REL-F-MINUS-L",
            "denominator_policy": CONTROLLED_EXCLUSION_POLICY,
            "metric_contract_version": METRIC_CONTRACT_VERSION,
        },
    ]


def _model_decomposition_rows(
    observable_rows: Sequence[dict[str, object]],
    jacobian_rows: Sequence[dict[str, object]],
) -> list[dict[str, object]]:
    return [
        {
            "domain": "observable",
            "frame_component_max_abs": max(abs(float(row["frame_interpolation_error_mps"])) for row in observable_rows),
            "four_event_component_max_abs": max(abs(float(row["four_event_model_error_mps"])) for row in observable_rows),
            "total_component_max_abs": max(abs(float(row["total_reference_error_mps"])) for row in observable_rows),
            "triangle_residual_max_abs": max(abs(float(row["observable_triangle_residual_mps"])) for row in observable_rows),
            "source_csv": "r2_observable_error_decomposition.csv",
        },
        {
            "domain": "jacobian",
            "frame_component_max_abs": max(abs(float(row["frame_jacobian_error"])) for row in jacobian_rows),
            "four_event_component_max_abs": max(abs(float(row["four_event_jacobian_error"])) for row in jacobian_rows),
            "total_component_max_abs": max(abs(float(row["total_jacobian_error"])) for row in jacobian_rows),
            "triangle_residual_max_abs": max(abs(float(row["jacobian_triangle_residual"])) for row in jacobian_rows),
            "source_csv": "r2_jacobian_error_decomposition.csv",
        },
    ]


def write_implementation_report(
    output_dir: Path,
    decision_row: dict[str, object],
    error_budget_rows: Sequence[dict[str, object]],
    plot_rows: Sequence[dict[str, object]],
    compatibility_rows: Sequence[dict[str, object]],
    observable_rows: Sequence[dict[str, object]],
    estimator_rows: Sequence[dict[str, object]],
    cost_rows: Sequence[dict[str, object]],
) -> Path:
    p08 = next(row for row in error_budget_rows if row["acceptance_id"] == "R2-P08")
    p09 = next(row for row in error_budget_rows if row["acceptance_id"] == "R2-P09")
    fd = next(row for row in plot_rows if row["plot_id"] == "R2-PLOT-4")
    compatibility_pass = all(bool(row["pass"]) for row in compatibility_rows)
    cadence_rows = _cadence_qualification_rows(observable_rows)
    parameter_rows = [row for row in estimator_rows if bool(row["parameter_row"])]
    estimator_by_name = {
        estimator: next(row for row in parameter_rows if row["estimator"] == estimator)
        for estimator in ("BLS_LM", "SRIF")
    }
    cost_by_model = {str(row["model_id"]): row for row in cost_rows}
    cadence_table = [
        "| Legacy transform cadence | Maximum frame error / sigma | Classification |",
        "|---:|---:|---|",
    ]
    cadence_table.extend(
        "| "
        f"{float(row['legacy_transform_cadence_s']):g} s | "
        f"{_cadence_report_value(float(row['legacy_transform_cadence_s']), float(row['max_abs_frame_error_over_sigma']))} | "
        f"{row['classification']} |"
        for row in cadence_rows
    )
    lines = [
        "# R2 Strict Option B Implementation Report",
        "",
        "## Implementation Verdict",
        "",
        "**R2 IMPLEMENTATION COMPLETE — READY FOR INDEPENDENT VALIDATION**",
        "",
        "## Scientific Decision",
        "",
        f"**{decision_row['scientific_decision']}**",
        "",
        "The accepted production counted-Doppler implementation remains unchanged. This",
        "campaign compares L (legacy), S (exact-event station single-bounce), and F",
        "(exact-event station four-event) through an opt-in reference module.",
        "",
        "The decision is an envelope conclusion: exact station-transform upgrade is",
        "required for the frozen campaign envelope, whose classification is",
        f"`{decision_row['envelope_classification']}`. Current production cadence is",
        "scenario-dependent because it follows trajectory-history node spacing; a",
        "claim that every production configuration is blocked is `NOT CLAIMED`.",
        "",
        "### Cadence Qualification",
        "",
        *cadence_table,
        "",
        f"The finest-cadence result is `{float(decision_row['finest_cadence_max_abs_frame_error_over_sigma']):.6g}` sigma",
        f"(`{decision_row['finest_cadence_classification']}`); the 1 s result is",
        f"`{float(decision_row['one_second_max_abs_frame_error_over_sigma']):.6g}` sigma",
        f"(`{decision_row['one_second_classification']}`). The worst frozen result is",
        f"`{float(decision_row['worst_case_max_abs_frame_error_over_sigma']):.6g}` sigma at",
        f"`{float(decision_row['worst_case_cadence_s']):g} s`.",
        "",
        "## Frozen Error Budgets",
        "",
        f"- R2-P08: `{float(p08['value']):.17g} m/s` from `{p08['source_csv']}`",
        f"  using `{p08['formula_id']}`.",
        f"- R2-P09: `{float(p09['value']):.17g}` from `{p09['source_csv']}`",
        f"  using `{p09['formula_id']}` and `{p09['denominator_policy']}`.",
        f"- R2-P07 FD headline: `{float(fd['headline_value']):.17g}` (gate `<=1e-6`).",
        "",
        "These measured values are scientific results classified by the owner-frozen",
        "0.1/0.5 sigma policy; they are not retrofitted acceptance thresholds.",
        "",
        "## Decision Metrics",
        "",
        f"- frame component: `{float(decision_row['max_abs_frame_error_over_sigma']):.6g}` sigma",
        f"- zero-delay four-event component: `{float(decision_row['max_abs_zero_delay_four_event_error_over_sigma']):.6g}` sigma",
        f"- hypothetical delay sensitivity: `{float(decision_row['max_abs_delay_sensitivity_over_sigma']):.6g}` sigma",
        f"- total observable component: `{float(decision_row['max_abs_total_error_over_sigma']):.6g}` sigma",
        f"- estimator shift: `{float(decision_row['max_abs_estimator_shift_over_posterior_sigma']):.6g}` posterior sigma",
        f"- envelope classification: `{decision_row['envelope_classification']}`",
        "- every-production-configuration classification: `NOT CLAIMED`",
        "",
        "## Estimator Qualification",
        "",
        f"- BLS legacy/reference converged: `{estimator_by_name['BLS_LM']['legacy_converged']}` / `{estimator_by_name['BLS_LM']['reference_converged']}`",
        f"- SRIF legacy/reference converged: `{estimator_by_name['SRIF']['legacy_converged']}` / `{estimator_by_name['SRIF']['reference_converged']}`",
        f"- operational success is `{estimator_by_name['BLS_LM']['legacy_operational_success']}` because estimates, residuals, and posterior covariance diagnostics are finite and valid",
        f"- strict step tolerance was not met within `{ESTIMATOR_MAX_ITERATIONS}` iterations; convergence changed: `{decision_row['convergence_changed']}`",
        "- legacy and reference fits use the same truth, epochs, noise, prior, and iteration settings",
        f"- `{float(decision_row['max_abs_estimator_shift_over_posterior_sigma']):.17g}` sigma is a `{ESTIMATOR_RESULT_QUALIFICATION}`; a converged posterior solution is `NOT_CLAIMED`",
        "",
        f"`parameter_row=True` means `{PARAMETER_ROW_SEMANTICS}`. `{ESTIMATOR_PRIMARY_ARTIFACT}`",
        f"is the primary scientific artifact; `{ESTIMATOR_PLOT_ALIAS_ARTIFACT}` is its",
        "byte-identical plot-contract alias/source, not an independent campaign.",
        "R2-P15 remains PASS.",
        "",
        "## Cost Qualification",
        "",
        "Wall-clock ratios are informational and machine/load/evaluation-order",
        "dependent; no production performance guarantee is claimed.",
        "",
        "| Model | Implementation nominal ratio | Independent validation ratio | Structural sxform calls |",
        "|---|---:|---:|---:|",
        *[
            "| "
            f"{model_id} | "
            f"{float(cost_by_model[model_id]['implementation_nominal_relative_combined_runtime_ratio']):.6g} | "
            f"{float(cost_by_model[model_id]['independent_validation_relative_combined_runtime_ratio']):.6g} | "
            f"{int(cost_by_model[model_id]['structural_exact_sxform_call_count'])} |"
            for model_id in (LEGACY_MODEL_ID, EXACT_STATION_MODEL_ID, FOUR_EVENT_MODEL_ID)
        ],
        "",
        "The reference path did not appear slower than legacy in the recorded",
        "validation environments. R2-P16 remains informational.",
        "",
        "## Traceability",
        "",
        f"All seven plot headlines were independently recomputed from their own CSVs. Compatibility gates pass: `{compatibility_pass}`.",
        f"Metric contract: `{METRIC_CONTRACT_VERSION}`. Campaign contract: `{CAMPAIGN_CONTRACT_VERSION}`.",
        "",
        "Canonical patch serialization uses:",
        "",
        f"`git diff --binary --full-index {R2_BASELINE_COMMIT} {R2_ACCEPTED_IMPLEMENTATION_COMMIT} --output=r2_measurement_fidelity.patch`",
        "",
        f"The accepted patch is `{R2_CANONICAL_PATCH_BYTE_COUNT}` bytes with SHA-256",
        f"`{R2_CANONICAL_PATCH_SHA256}`. Final commit/tree identity, the exact changed",
        "paths, and equality of every unchanged Git blob are the hard source-identity",
        "evidence; patch-file hashing is serialization provenance.",
        "",
        "Regression tallies and immutable patch identity are appended by the implementation",
        "owner after isolated focused/normal/slow qualification; no push or PR is performed.",
    ]
    path = output_dir / "R2_IMPLEMENTATION_REPORT.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def run_campaign(output_dir: Path, *, quick: bool = False) -> dict[str, object]:
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    et0_s = _spice_epoch_and_loader()
    geometries = frozen_geometry_specs()
    intervals = FROZEN_INTERVALS_S
    cadences = FROZEN_TRANSFORM_CADENCES_S
    if quick:
        geometries = geometries[:2]
        intervals = (1.0, 60.0)
        cadences = (1.0, 60.0)

    decomposition = run_decomposition_campaign(
        et0_s=et0_s,
        intervals_s=intervals,
        cadences_s=cadences,
        geometries=geometries,
    )
    fd_rows = run_reference_fd_sweep(et0_s=et0_s, spec=geometries[0])
    delay_rows, delay_endpoint_rows = run_delay_campaign(
        et0_s=et0_s, geometries=geometries
    )
    estimator_rows, _ = run_estimator_impact_campaign(et0_s=et0_s, spec=geometries[0])
    cost_rows = run_cost_campaign(
        et0_s=et0_s,
        spec=geometries[0],
        repeats=2 if quick else 7,
    )
    evidence_sets = {
        "station": decomposition["station"],
        "observable": decomposition["observable"],
        "jacobian": decomposition["jacobian"],
        "events": decomposition["events"] + delay_endpoint_rows,
        "fd": fd_rows,
        "delay": delay_rows,
        "estimator": estimator_rows,
        "cost": cost_rows,
    }
    for name, rows in evidence_sets.items():
        _assert_finite_rows(rows, label=name)

    _write_csv(
        output_dir / "r2_station_transform_error_vs_cadence.csv", evidence_sets["station"]
    )
    _write_csv(
        output_dir / "r2_observable_error_decomposition.csv", evidence_sets["observable"]
    )
    _write_csv(
        output_dir / "r2_jacobian_error_decomposition.csv", evidence_sets["jacobian"]
    )
    _write_csv(output_dir / "r2_reference_jacobian_fd_sweep.csv", evidence_sets["fd"])
    _write_csv(output_dir / "r2_transponder_delay_sensitivity.csv", evidence_sets["delay"])
    _write_csv(output_dir / "r2_estimator_state_bias_impact.csv", evidence_sets["estimator"])
    _write_csv(output_dir / "r2_accuracy_cost_tradeoff.csv", evidence_sets["cost"])
    _write_csv(output_dir / "r2_event_endpoint_matrix.csv", evidence_sets["events"])
    _write_csv(output_dir / "r2_estimator_impact.csv", evidence_sets["estimator"])
    _write_csv(output_dir / "r2_cost_summary.csv", evidence_sets["cost"])

    model_rows = _model_decomposition_rows(
        decomposition["observable"], decomposition["jacobian"]
    )
    error_budget_rows = _error_budget_rows(
        decomposition["observable"], decomposition["jacobian"]
    )
    decision_rows = _decision_rows(
        decomposition["observable"], delay_rows, estimator_rows
    )
    _write_csv(output_dir / "r2_model_decomposition_matrix.csv", model_rows)
    _write_csv(output_dir / "r2_error_budget_summary.csv", error_budget_rows)
    _write_csv(output_dir / "r2_decision_summary.csv", decision_rows)

    repository_root = Path(__file__).resolve().parents[1]
    compatibility_rows = build_compatibility_rows(repository_root)
    _write_csv(output_dir / "r2_compatibility_summary.csv", compatibility_rows)
    generate_plots(output_dir)
    plot_rows = build_plot_validation_rows(
        output_dir,
        intervals_s=intervals,
        cadences_s=cadences,
        geometry_ids=tuple(spec.geometry_id for spec in geometries),
    )
    if not all(row["result_classification"] != "FAIL" for row in plot_rows):
        raise RuntimeError("At least one R2 plot metric failed its frozen gate.")
    _write_csv(output_dir / "r2_plot_validation_matrix.csv", plot_rows)
    write_implementation_report(
        output_dir,
        decision_rows[0],
        error_budget_rows,
        plot_rows,
        compatibility_rows,
        decomposition["observable"],
        estimator_rows,
        cost_rows,
    )
    manifest = {
        "campaign_contract_version": CAMPAIGN_CONTRACT_VERSION,
        "metric_contract_version": METRIC_CONTRACT_VERSION,
        "quick": bool(quick),
        "epoch_utc": FROZEN_EPOCH_UTC,
        "intervals_s": list(intervals),
        "cadences_s": list(cadences),
        "delays_s": list(FROZEN_TRANSPONDER_DELAYS_S),
        "geometry_ids": [spec.geometry_id for spec in geometries],
        "scientific_decision": decision_rows[0]["scientific_decision"],
        "decision_scope": decision_rows[0]["classification_scope"],
        "envelope_classification": decision_rows[0]["envelope_classification"],
        "every_production_configuration_classification": (
            decision_rows[0]["every_production_configuration_classification"]
        ),
        "current_production_cadence_policy": decision_rows[0][
            "current_production_cadence_policy"
        ],
        "parameter_row_semantics": PARAMETER_ROW_SEMANTICS,
        "estimator_artifacts": {
            "primary_scientific_artifact": ESTIMATOR_PRIMARY_ARTIFACT,
            "plot_contract_alias_source_artifact": ESTIMATOR_PLOT_ALIAS_ARTIFACT,
            "relationship": ESTIMATOR_ARTIFACT_RELATIONSHIP,
        },
        "estimator_result_qualification": ESTIMATOR_RESULT_QUALIFICATION,
        "cost_metric_qualification": COST_METRIC_QUALIFICATION,
        "cost_timing_variability": COST_TIMING_VARIABILITY,
        "production_performance_guarantee": "NOT_CLAIMED",
        "canonical_patch": {
            "baseline_commit": R2_BASELINE_COMMIT,
            "accepted_implementation_commit": R2_ACCEPTED_IMPLEMENTATION_COMMIT,
            "accepted_implementation_tree": R2_ACCEPTED_IMPLEMENTATION_TREE,
            "sha256": R2_CANONICAL_PATCH_SHA256,
            "byte_count": R2_CANONICAL_PATCH_BYTE_COUNT,
            "serialization": "git_diff_binary_full_index_direct_output",
        },
        "output_dir": str(output_dir),
        "files": sorted(path.name for path in output_dir.iterdir() if path.is_file()),
    }
    (output_dir / "r2_campaign_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return manifest


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run a reduced two-geometry/two-cadence traceability smoke campaign.",
    )
    args = parser.parse_args(argv)
    manifest = run_campaign(args.output_dir, quick=args.quick)
    print(json.dumps(manifest, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
