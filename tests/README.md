# Test suite

Tests retain their existing flat paths and pytest node identities because
many science and desktop tests reuse helpers across files. Default discovery
is `tests/` in the worktree-local `pyproject.toml`; no tests were removed or hidden
as part of repository reorganization.

| Group | Representative files |
| --- | --- |
| Unit | `test_geometry.py`, `test_orbit.py`, `test_config.py` |
| Integration | `test_scenarios.py`, `test_scenario_config.py`, `test_desktop_workflow.py` |
| Regression/contracts | `test_od_contracts.py`, `test_force_contract.py`, `test_harden_import_isolation.py` |
| Scientific qualification | `test_r*.py`, `test_harden_*.py`, `test_f1_*.py`, `test_kp*.py` |
| Desktop | `test_tracking_*.py`, `test_workspace_*.py`, `test_mission_overview.py` |

Install the editable package first. Run `python -m pytest -p
tests.desktop_preferences -ra` for the combined suite with isolated desktop
preferences. `python -m pytest` also discovers the same suite; the preferences
plugin protects local user settings during GUI checks.

`python tools/run_public_checks.py` runs the existing public subset with
external-data overrides pointed at empty temporary directories.
`python tools/run_tier.py <tier>` runs one CI tier: `commit`, `pr`, `nightly` or another
name from `--list`. Every test has a level (L0–L7) and resource markers;
[test levels and CI](../docs/assurance/test-levels.md) defines them.

Tests at level L2 and above fail when a SPICE kernel or a gravity field is missing. Tests
that need other external study data are skipped. Historical provenance
tests need Git history and Windows filtered-checkout line endings. Long study
campaigns are manual and are not added to default CI.

The nightly tier also runs the slow tests: seeded Monte Carlo, long-arc UKF,
counted-Doppler light time, square-root stress and scenario handoff. To run them
locally, set `LUNAR_OD_RUN_SLOW_TESTS=1` and remove the override afterward.
