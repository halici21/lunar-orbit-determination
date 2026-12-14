# Repository size report, 2026-12 (WP7.7)

Report only. Nothing was moved, deleted or rewritten, and Git LFS was not set up.
Every recommendation below needs the owner's decision.

## Method

Measured on 2026-12-12 against `origin/main` at `b74129a`:

- tracked files: `git ls-tree -r -l origin/main` (blob sizes as stored in Git, so
  text files count with LF line endings);
- history: `git rev-list --objects origin/main | git cat-file --batch-check`;
- packed object store: `git count-objects -vH` on the shared `.git` (it also holds
  the objects of other local branches and tags, so it is an upper bound for `main`).

1 MiB = 1 048 576 bytes. All values are measured, none are estimates.

## Totals

| quantity | value |
|---|---|
| tracked files on `main` | 2096 files, 98 386 060 bytes (93.83 MiB) |
| commits on `main` | 1010 |
| distinct blobs in `main` history | 4707 blobs, 175.93 MiB uncompressed |
| blobs of 1 MiB or more in `main` history | 21 blobs, 49.27 MiB |
| packed object store (shared `.git`, all refs) | 48.36 MiB in 4 packs, plus 12.33 MiB loose |
| tracked files of 5 MiB or more | 0 (largest: `phase_c3_station_reference.npz`, 5 239 000 bytes = 4.996 MiB) |
| tracked files of 1 MiB or more | 20 files, 46.25 MiB (49 % of the tracked size) |

## Size by top-level folder

| folder | files | MiB |
|---|---:|---:|
| `studies/` | 1092 | 68.71 |
| `docs/` | 256 | 15.47 |
| `tests/` | 281 | 3.10 |
| `archive/` | 97 | 2.28 |
| `src/` | 97 | 1.82 |
| `examples/` | 58 | 0.96 |
| `desktop_app/` | 69 | 0.77 |
| `.claude/` | 69 | 0.20 |
| `legacy/` | 6 | 0.19 |
| `tools/` | 33 | 0.16 |
| `fixtures/` | 3 | 0.10 |
| `.github/` | 14 | 0.03 |
| root files | 11 | 0.02 |
| `requirements/` | 7 | 0.00 |
| `LICENSES/` | 2 | 0.00 |
| `data/` | 1 | 0.00 |

Inside `studies/`, `studies/phase17/results/` alone holds 643 files and 64.01 MiB
(68 % of the tracked size): JSON 447 files / 37.99 MiB, NPZ 11 / 17.85 MiB,
PNG 66 / 4.43 MiB, CSV 86 / 3.57 MiB. Next are `docs/images/` (4.81 MiB),
`docs/figures/` (4.63 MiB), `docs/development/` (4.44 MiB) and
`studies/phase17/scripts/` (2.43 MiB).

By file type over the whole tree: JSON 41.99 MiB, NPZ 17.85 MiB, PNG 10.86 MiB,
Python 9.29 MiB, CSV 4.85 MiB, Markdown 3.04 MiB, ZIP 3.00 MiB.

## Largest 30 tracked files

| # | MiB | path |
|---:|---:|---|
| 1 | 5.00 | `studies/phase17/results/phase_c3_station_reference.npz` |
| 2 | 4.11 | `studies/phase17/results/phase17_d23_cells.json` |
| 3 | 3.84 | `studies/phase17/results/phase_c2_erfa_reference.json` |
| 4 | 3.45 | `studies/phase17/results/phase17_r1o_cd1_raw_results.json` |
| 5 | 3.00 | `docs/figures/benchmark/raw-trials.zip` |
| 6 | 2.89 | `studies/phase17/results/wp4_10r_formal_handoff_confirmation.npz` |
| 7 | 2.55 | `studies/phase17/results/phase17_kp1_raw_results.json` |
| 8 | 2.38 | `studies/phase17/results/wp4_11_filter_stress_matrix_confirmation.npz` |
| 9 | 2.16 | `studies/phase17/results/phase17_r1od4_raw_results.json` |
| 10 | 2.12 | `studies/phase17/results/eu_m4_student_t_dof.json` |
| 11 | 1.82 | `studies/phase17/results/wp4_10_formal_handoff_confirmation.npz` |
| 12 | 1.78 | `studies/phase17/results/phase_d2_default_baseline.npz` |
| 13 | 1.74 | `studies/phase17/results/eu_m3_bias_process.json` |
| 14 | 1.51 | `studies/phase17/results/eu_m6_sigma_point_smoother.json` |
| 15 | 1.50 | `studies/phase17/results/phase17_r1od3_raw_results.json` |
| 16 | 1.39 | `studies/phase17/results/wp5_5_second_dataset.json` |
| 17 | 1.29 | `studies/phase17/results/phase_c3i_reference.npz` |
| 18 | 1.29 | `studies/phase17/results/phase_c3i_reference_run1.npz` |
| 19 | 1.24 | `studies/phase17/results/eu_m7b_kalman_conditioning.json` |
| 20 | 1.18 | `studies/phase17/results/phase_c2i_erfa_reference.npz` |
| 21 | 0.97 | `studies/phase17/results/phase17_r1od4_calibration.csv` |
| 22 | 0.77 | `docs/development/numerical-core/experiments.json` |
| 23 | 0.74 | `studies/phase17/results/phase17_r1od2_results.json` |
| 24 | 0.71 | `studies/phase17/results/phase17_kp1_primary_results.csv` |
| 25 | 0.65 | `studies/phase17/results/wp3_2_s5_replication.json` |
| 26 | 0.64 | `docs/media/desktop/desktop-walkthrough.mp4` |
| 27 | 0.61 | `docs/development/repository_hygiene/pre_cleanup_inventory.json` |
| 28 | 0.52 | `docs/development/repository_hygiene/post_cleanup_inventory.json` |
| 29 | 0.50 | `studies/phase17/results/eu_m7_kalman_conditioning.json` |
| 30 | 0.49 | `studies/phase17/results/phase_d3_ekf_rts_comparison.json` |

History holds two versions of `docs/figures/benchmark/raw-trials.zip`
(3.17 MiB and 3.14 MiB blobs); every other large blob exists once.

## Candidates for release assets or LFS

A file is a candidate when it is 1 MiB or more and is a raw or intermediate result,
not code or a curated record. "Readers" counts the files that name it (`git grep`
of the file stem); a reader means the move needs a fetch step or a path change.

| file | MiB | readers found | note |
|---|---:|---|---|
| `phase_c3_station_reference.npz` | 5.00 | 1 study script | reference data of Phase C3 |
| `phase17_d23_cells.json` | 4.11 | 1 study script | raw cells |
| `phase_c2_erfa_reference.json` | 3.84 | 2 study scripts | reference data of Phase C2 |
| `phase17_r1o_cd1_raw_results.json` | 3.45 | 1 study script | raw results |
| `wp4_10r_formal_handoff_confirmation.npz` | 2.89 | none in code | confirmation arrays |
| `phase17_kp1_raw_results.json` | 2.55 | 3 study scripts | raw results |
| `wp4_11_filter_stress_matrix_confirmation.npz` | 2.38 | none in code | confirmation arrays |
| `phase17_r1od4_raw_results.json` | 2.16 | 3 study scripts | raw results |
| `wp4_10_formal_handoff_confirmation.npz` | 1.82 | none in code | confirmation arrays |
| `phase_d2_default_baseline.npz` | 1.78 | 1 study script | baseline arrays |
| `phase17_r1od3_raw_results.json` | 1.50 | 1 study script | raw results |
| `phase_c3i_reference.npz`, `phase_c3i_reference_run1.npz` | 2.58 | 1 study script | reference arrays |
| `phase_c2i_erfa_reference.npz` | 1.18 | 2 study scripts | reference arrays |

Together these are 35.24 MiB (38 % of the tracked size).

Not candidates without more work, because a test, tool or library module reads them
or their hash is a protected record:

- `docs/figures/benchmark/raw-trials.zip` (3.00 MiB): read by `tests/test_paired_benchmark.py`
  and `tools/curate_benchmark.py`; its SHA-256 is checked by `tools/check_repository.py`
  through `docs/figures/benchmark/published.json`.
- `wp5_5_second_dataset.json` (1.39 MiB): read by `tests/test_grail_real_doppler_residual_rms.py`.
- `eu_m3_bias_process.json`, `eu_m4_student_t_dof.json`, `eu_m7b_kalman_conditioning.json`
  (5.10 MiB): named in the library modules `bias_process_fit.py`, `student_t_dof.py`,
  `kalman_conditioning.py` (provenance references).
- `eu_m6_sigma_point_smoother.json` (1.51 MiB): read by 2 study scripts.
- `docs/media/desktop/desktop-walkthrough.mp4` (0.64 MiB): curated evidence, hash checked
  by `tools/check_repository.py` through `docs/media/desktop/recording.json`.

A move to release assets does not shrink the clone: the blobs stay in history. Only a
history rewrite (for example `git filter-repo`) removes them, and that changes every
commit hash cited in reports, memory notes and frozen records.

## `archive/` WIP copies

`archive/` holds 97 files, 2.28 MiB (`archive/README.md`: byte-exact, not imported,
not collected by tests).

| folder | files | MiB | content |
|---|---:|---:|---|
| `archive/worktree_snapshots/` (10 snapshots) | 37 | 1.28 | uncommitted worktree content of 2026-09-24 (`changes.patch`, `untracked/`, `meta.json`) |
| `archive/branch_consolidation_2026-10-10/` | 24 | 0.62 | conflict versions and dirty-worktree content of the 2026-10-10 consolidation |
| `archive/phase_notes/` | 29 | 0.33 | July-September phase reports, run logs, patches |
| `archive/phase17_orphans/` | 4 | 0.02 | two untracked Phase 17-R1O-D scripts against a superseded API |
| `archive/index.json`, `README.md`, `.gitattributes` | 3 | 0.02 | index |

The ten snapshot folders are: `python_port` (0.125 MiB),
`python_port_p0b2_final_closure_20260716_181920` (0.225),
`python_port_p0b2_final_requal_validate_20260715_203553` (0.227),
`python_port_p0b2_final_validate_20260715_004152` (0.212),
`python_port_p0b2ab_validate_20260714_204309` (0.070),
`python_port_p0b2c1_validate_20260714` (0.108),
`python_port_p0b2c3_validate_20260714_230333` (0.126),
`python_port_p0b2d1_validate_20260714_235625` (0.152),
`python_port_phase17r0` (0.020),
`python_port_r1_r4_phase1_complete_20260810_090000` (0.019).

The tag `snapshot/phase17r0-desktop-wip-2026-10-10` already preserves the
former branch heads. Files outside `archive/` cite paths inside it (for example
`archive/phase_notes/*` names the hashes of `two_way_range.py` and
`two_way_counted_doppler_reference.py`), so a move must keep or redirect those
citations.

## Owner decisions

1. **Speed-of-light copies in protected modules.** WP7.7 removed every unprotected
   copy (see [authoritative-implementations.md](authoritative-implementations.md)). Seven
   copies remain in byte-frozen modules: `measurements.py`, `radiometrics.py`,
   `media.py`, `relativistic_light_time.py`, `rf/link_budget.py`, `visibility.py`,
   `lunar_landmark_optical.py`. Removing them changes protected bytes and needs an
   authorized additive re-freeze (REQ-SW-007) of `path-migration.json` and the R2/R3
   hash tables. `constants.py` is byte-frozen too. Decide: authorize that re-freeze
   as a follow-up, or keep the copies under the drift guard in `tests/test_constants.py`.
2. **Large study results (35.24 MiB, table above).** Options: (a) keep in Git;
   (b) publish as release assets of a tag and add a fetch step to the reading
   scripts; (c) Git LFS for new large results only (LFS adds a dependency for every
   clone and CI job). None of these shrinks history without a rewrite.
3. **History rewrite.** Removes 49.27 MiB of large blobs from history but changes
   every commit hash. Recommended against unless clone size becomes a real problem.
4. **`archive/` (2.28 MiB).** Option: move `archive/` to a dedicated branch (for
   example `archive/wip-copies`) or tag and leave `archive/README.md` as a pointer.
   Saving on `main` is 2.28 MiB of working tree; history is unchanged.
5. **Size guard.** Option: add a check to `tools/check_repository.py` that fails on a
   new tracked file above a threshold (for example 5 MiB). Not done here.
