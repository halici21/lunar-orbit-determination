# Test levels and CI cadence

V&V programme work packages WP7.1 and WP7.2 (requirements REQ-SW-002 and REQ-SW-003,
finding TST-01). Every test carries exactly one **verification level**, chosen by the
oracle it relies on, plus **resource markers** for what it needs. CI selects tests by
marker, so each cadence runs a stated set rather than a hand-kept file list.

## Levels

| Level | Marker | Oracle | Tests (2026-12-16) |
|---|---|---|---|
| L0 | `analytic` | closed form, convex reference problem, invariant, same-model recovery | 1278 |
| L1 | `derivative` | finite-difference or Richardson check of a Jacobian, STM or partial | 384 |
| L2 | `external_oracle` | independent tool or record: SPICE, ERFA/SOFA, Orekit, MATLAB fixtures, published standards | 369 |
| L3 | `model_mismatch` | truth and estimator deliberately use different models | 11 |
| L4 | `statistical` | Monte Carlo, NIS/NEES, chi-square, whiteness | 59 |
| L5 | `real_data` | real tracking or real gravity-field data | 9 |
| L6 | `golden` | frozen record of the project's own outputs (snapshots, approved bytes) | 305 |
| L7 | `contract_negative` | interface, schema, provenance, UI-workflow and fail-closed contracts | 1904 |

The total is 4319 tests, collected at `73a91e4` without the external campaign data.

Resource markers: `benchmark` (wall-clock speed assertions, WP7.3), `spice` (1328 tests), `campaign` (283), `qt` (590), `numba` (194),
`gravity` (36), `reference_platform` (15) and `slow` (30). The derived marker `requires_kernels` (485) marks every `spice` test at L2
or above.

The counts show where the suite is thin: L3 and L5 are small, as the independent
assessment reported (TST-02). The levels make that gap visible; they do not close it.

## Where the levels come from

The levels are kept in one table, [`tests/levels.py`](../../tests/levels.py), and
applied by [`tests/conftest.py`](../../tests/conftest.py) at collection. Test files
carry no level markers, so parallel work on test files does not collide. A test is
classified by, in order:

1. a level marker written on the test itself (for a single exception);
2. the longest `NODE_LEVELS` entry that prefixes its node id;
3. the `FILE_LEVELS` row of its file.

A file with no row is **unclassified**. An ordinary run lists it under
"unclassified tests (WP7.1)" with the row to add. Every CI tier runs with
`--strict-levels`, which stops before running anything and prints that row. The
check in [`tests/test_levels.py`](../../tests/test_levels.py) fails until the row is
added. To fix a new file, add one row to `FILE_LEVELS`:

```python
    "test_new_feature.py": (_X, "spice"),   # level, resource markers
```

All markers are registered in `pyproject.toml` and pytest runs with `--strict-markers`.
The level is a file-wide default: a file of mostly finite-difference checks is L1 even
if it also holds a few analytic tests. Refine single tests with `NODE_LEVELS` where
the difference matters for selection.

## Missing kernels fail (REQ-SW-003)

- A `spice` test at L2 or above (`requires_kernels`) **fails** at setup when the
  DE440 or DE421 kernel set does not resolve. It never skips.
- `--require-kernels` extends this to every `spice` test. The kernel-backed tiers
  pass it, so no kernel test in those tiers can skip either.
- A run without kernels must leave these tests out explicitly with `-m`; the
  deselection then shows in the pytest summary. The commit tier uses `not spice`.
- A `gravity` test needs the lunar gravity-field files GL1800F
  (`$LUNAR_OD_GRAVITY_ROOT/gl1800f/jggrx_1800f_sha.tab`, 198 MB) and GRGM1200A
  (`$LUNAR_OD_GRAVITY_ROOT/grgm1200a/gggrx_1200a_sha.tab`, 88 MB; owner decision
  2026-12-06). It **fails** at setup when either file is missing. The commit tier
  deselects it (`not gravity`). The PR and nightly tiers run it:
  [`tools/fetch_gravity.py`](../../tools/fetch_gravity.py) places both files from the
  CI cache or the `ci-gravity-2026-12-04` pre-release assets (byte-identical copies of
  NASA PDS products JGGRX_1800F_SHA and GGGRX_1200A_SHA) and exits 1 unless each
  SHA-256 is the pinned value, so a missing or altered file fails the job.
- Local runs resolve the files only through `LUNAR_OD_GRAVITY_ROOT` (default
  `<project>/python_port/data/gravity`); nothing falls back to another folder. To use
  local copies, for example GRGM1200A in `<project>/_archive/data/`, fill a root with
  the tool (it verifies the hashes and copies, no download) and point the variable at it:

  ```powershell
  python tools/fetch_gravity.py --dest outputs/gravity --source-dir ../python_port/data/gravity --source-dir ../_archive/data
  $env:LUNAR_OD_GRAVITY_ROOT = "$PWD/outputs/gravity"
  ```

## Reference platform for SIMD-sensitive gates

Some predeclared gates sit within floating-point or integration-floor distance of
their thresholds. Their measured value depends on the CPU instruction set: whether
numpy dispatches AVX-512 or only AVX2, and which CPU Numba compiles for. GitHub
assigns hosted runners at random, so these gates gave a different verdict from
run to run. The measurements are in
`studies/phase17/results/wp7_1_platform_gate_values/` (script: [`wp7_1_platform_gate_values.py`](../../studies/phase17/scripts/wp7_1_platform_gate_values.py)):

| Gate (test) | Threshold | numpy AVX-512 (recorded) | numpy AVX2 |
|---|---|---|---|
| S1 T_G5(a) (`test_tide_stm_matches_repropagation_and_omitting_its_gradient_does_not`) | ≤ 1e-7 | 7.37e-8 PASS | 1.43e-7 FAIL |
| D5 G1 (`test_dmc_stm_matches_central_finite_differences`) | ≤ 1e-6 per column | 7.90e-7 PASS | 1.18e-6 FAIL |
| S2 L_G6 (`test_six_42_and_48_state_paths_carry_the_same_lrp`, 4 cases) | ≤ 1e-5 m | 3 FAIL, 1 PASS | 4 PASS |

Seven PR-tier records behave the same way (PR tier run 46058025452; per-runner
measurement in diagnostic runs 46927948546 and 46929308602, saved beside the gate
values): WP2.6 Δ-DOR G11, WP2.6 landmark G2/G3/G5 and WP2.7 G2 are bit-exact
records, and WP4.2r G4 records a convergence path (`J-Stab`, 14 iterations). On
four different AVX-512 runner CPUs they reproduce the record; on AVX2 runners all
seven differ (G4: `Converged`, 37). WP2.7 G3 also depends on the Windows C runtime:
its `asin` input is bit-identical on the recording machine and on AVX-512 runners,
but `asin` (numpy's float64 arcsin is the CRT `asin` on Windows) returns a different
last bit under ucrtbase 10.0.20348 (Windows Server 2022) than under 10.0.26100.

Two K_SRP estimator tests followed on 2026-12-04 (PR tier runs 47379706170,
47381552935 and 47385364840; diagnostic run 47413478863, summary
`ci_run47413478863_identity_platform.txt`). On the reference platform HARDEN-BLS1
`test_bound_active_step_lets_the_orbit_converge_when_k_sits_at_zero` rejects 1
negative-K step (37 iterations) and HARDEN-D29
`test_a_strengthened_step_regularizer_still_does_not_pull_the_estimate` measures
2.06e-3 sigma (threshold 1e-2). On the four hosted runners where numpy dispatched
AVX-512 (ucrtbase 10.0.20348; EPYC 9V74 ×2, EPYC 9V45, Xeon 8370C) both fail with
identical values: 0 rejections (31 iterations) and 1.22e-2 sigma. On the two
hosted runners without AVX-512 dispatch both pass.

**Rule.** The verdict of such a gate is the verdict on the **reference platform**:
numpy dispatches `AVX512F` and `AVX512_SKX`; Numba compiles for a host CPU with
`avx512f` and no `NUMBA_CPU_NAME`, `NUMBA_CPU_FEATURES` or `NUMBA_DISABLE_JIT`
override; and the Windows C runtime is ucrtbase build 26100
([`tests/reference_platform.py`](../../tests/reference_platform.py)). All recorded
verdicts of these 15 tests were produced there. Windows Server 2022 runners
(ucrtbase 10.0.20348) are therefore never the reference platform. No threshold changed. A FAIL
on the reference platform stays a FAIL, and an off-platform PASS is not evidence.

- The tests carry the `reference_platform` resource marker (rows in `tests/levels.py`).
- The commit and PR tiers exclude them (`not reference_platform`).
- Off the reference platform they **skip** with the reason, so a nightly run on an
  AVX2 runner shows them as skipped, not as passed or failed.
- `python tools/run_tier.py reference` runs them with `--reference-platform`: off
  the reference platform every one of them **fails** at setup, so the tier cannot
  report a verdict from the wrong machine.

Two R2 tests (2026-12-15) depend on the CPU in the same way but keep running everywhere.
On AVX2 runners, and locally with `OPENBLAS_CORETYPE=Haswell`,
`test_estimator_metadata_qualifies_nonconvergence_alias_and_selector` measures 0.0186675
against the pin 0.0187477: the pin is exact on the reference platform and checked to
1 % off it. Five OpenBLAS kernels (SkylakeX, Haswell, Zen, Sandybridge, Nehalem) meet the
1 %; the SSE3-only Prescott kernel (0.0090673) does not (no recorded hosted run used it).
`test_r3_p04b_a07_production_is_no_worse_than_model_s_against_truth` does not rank errors below one rounding quantum. An `OPENBLAS_CORETYPE` override also
makes a machine differ from the reference platform.

`campaign` data is a separate case: hosted runners never have it, so those tests
still skip there. They run in the local kernel-backed full regression.

Git history is a hosted-runner requirement too: the golden provenance tests
(`test_r2_measurement_fidelity.py`, `test_desktop_bridge_provenance.py`) read recorded
commits, so the nightly workflow checks out the full history (`fetch-depth: 0`).

## Cadence

[`tools/run_tier.py`](../../tools/run_tier.py) defines each tier; run
`python tools/run_tier.py --list` to print them.

| Tier | When | Selection (`-m`) | Kernels | Tests (2026-12-16) | Workflow |
|---|---|---|---|---|---|
| commit | every push and PR | `(analytic or derivative or contract_negative) and not spice and not campaign and not qt and not slow and not reference_platform and not gravity and not benchmark` | none | 2021 | [Scientific tiers](../../.github/workflows/scientific-tiers.yml) |
| desktop | manual, before pushing a desktop change | `qt and not slow and not spice and not campaign` | none | 583 | none; see below |
| pr | every PR | `(external_oracle or ((analytic or derivative or contract_negative) and spice)) and not campaign and not qt and not slow and not reference_platform and not benchmark` | required, plus GL1800F and GRGM1200A | 1157 | Scientific tiers |
| reference | manual, on the reference platform (recording machine) | `reference_platform` | required | 15 | none (hosted runners are not guaranteed to be the reference platform) |
| nightly | 01:17 UTC daily, manual | all tests, slow tests on (L3 + L4 + full regression) | required | 4319 | [Scientific nightly](../../.github/workflows/scientific-nightly.yml) |
| release | `v*` tags, manual | `real_data` | required | 9 | Scientific nightly |
| random | manual (WP7.3, REQ-SW-004) | `not benchmark`, shuffled by pytest-randomly with `--randomly-seed=N` | required | full regression | none |

The required **Public checks** workflow runs 27 of the 43 desktop (`qt`) test files: the
ones that `TEST_FILES` in [`tools/run_public_checks.py`](../../tools/run_public_checks.py)
names. The other 16 run only in the nightly tier, so run the desktop tier before you push a
desktop change. The four
required checks (Windows public checks, Documentation build, Library qualification,
Dependencies review) keep their names and content. The scientific tiers are added
alongside them and are not required checks.

`tests/test_desktop_page_captures.py` compares every desktop page with its committed
capture in [`docs/images/pages`](../images/README.md). The pixels are comparable only with
the recorded font files. With other fonts, as on the hosted runners, the comparison skips
and names the files (with `--reference-platform` it fails); the pages are still rendered
and checked for parts that are cut off at the side. A Windows font update therefore needs
`python tools/capture_desktop_pages.py --update`.

Every tier passes its name to pytest in `LUNAR_OD_TEST_TIER`; the session record in
`results/test_runs/` keeps it with the level counts, and the desktop Arşiv › Test koşuları
tab shows each tier's latest run, flagged `↺ Eski` after three days, on another commit or
with uncommitted changes.

```powershell
python tools/run_tier.py commit
python tools/run_tier.py desktop
python tools/run_tier.py pr
python tools/run_tier.py reference
python tools/run_tier.py nightly
python tools/run_tier.py random -- --randomly-seed=20261206
```

## Order independence (WP7.3, REQ-SW-004)

- The SPICE kernel pool is process-global. No test calls `kclear()`; a test that needs a
  selective pool uses [`tests/spice_pool.py`](../../tests/spice_pool.py) (`furnish_only`,
  `restore`). Autouse guards in `tests/conftest.py` restore the pool after every test and
  every module that changes it. Pool variables written with `pdpool` are not covered; the
  one test that writes them restores them itself.
- The session baseline is set once in `pytest_sessionstart`: the campaign module (when
  present) is imported on DE421, then the default kernel pool is loaded. Importing
  `conftest.py` changes no SPICE, environment or import state.
- The campaign module is shared too. Study code rebinds its globals (campaign worker
  `_init()` installs the legacy Earth guard). Autouse guards restore its global bindings
  after every test and every module ([`tests/campaign_state.py`](../../tests/campaign_state.py)).
  The `campaign_module` fixture returns the module imported at session start, never a
  stand-in that a test put in `sys.modules`.
- `benchmark` marks wall-clock speed assertions. The commit, PR and random-order runs
  leave them out; nightly runs them.
- Tests that assert on a frozen `studies/phase17/results/*.json` record are `golden` (L6).
- `pytest-randomly` (dev extra) is off by default (`-p no:randomly` in `addopts`).
  `tools/run_tier.py random` enables it; pass the seed after `--`.
- [`tests/test_wp7_3_test_hygiene.py`](../../tests/test_wp7_3_test_hygiene.py) checks these rules.

## Kernels in CI

Kernels are never committed. [`tools/fetch_kernels.py`](../../tools/fetch_kernels.py)
assembles the CI set: both ephemerides and both Earth-orientation profiles, plus the
station SPK and the high-precision Earth PCK the tests furnish directly. It checks
every file against the SHA-256 in `lunar_od.kernel_manifest` and takes each file
from, in order:

1. the verified copy in the Actions cache (`outputs/kernels`, keyed on the manifest);
2. `--source-dir` (a local validated kernel directory);
3. the zip at the repository secret `LUNAR_OD_KERNEL_ARCHIVE_URL`, with
   `LUNAR_OD_KERNEL_ARCHIVE_TOKEN` as an optional bearer token;
4. the NAIF URL recorded in the manifest.

NAIF rotates several of the validated files (the Earth predict and high-precision
PCKs, the versioned lunar frame kernel), so step 4 alone cannot rebuild the set.
Build the archive once from the validated local set and host it:

```powershell
python tools/fetch_kernels.py --make-archive outputs/lunar-od-kernels.zip --source-dir $env:USERPROFILE\Documents\mice\kernels
```

Until the secret is set, the kernel-backed jobs fail at "Verify or fetch SPICE
kernels" and list each missing kernel. That failure is intended: a kernel tier that
skips would hide exactly what REQ-SW-003 forbids.
