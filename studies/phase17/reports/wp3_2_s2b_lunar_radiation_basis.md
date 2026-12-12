# F3 WP3.2 S2-B — Sun-aligned azimuth basis for the lunar radiation (LRP) cap quadrature

- **Date:** 2026-12-12
- **Request:** owner, 2026-12-12 (chat): fix the seed-axis switch named by the external audit of 2026-12-04
  (section 3.1, `lunar_radiation.py`).
- **Predeclaration:** `studies/phase17/configs/wp3_2_s2b_lunar_radiation_basis_predeclaration.json`, committed in
  `b434013` before any code change, test change or number.
- **Code and tests:** `0df4789` (`src/lunar_od/lunar_radiation.py` `_kernel` only;
  `tests/test_wp3_2_lunar_radiation.py`: B_G1, B_G2, B_G3 near-line, B_G5 in place of L_G2's parity).
- **Results:**
  - `results/wp3_2_s2b_basis_gates.json`: B_G1–B_G5 and the informational L_G6 re-run, at `0df4789` (clean `src`).
    Script `scripts/wp3_2_s2b_basis_gates.py`.
  - `results/wp3_2_s2b_diagnostic.json`: exploratory, written after the B_G3 and B_G5 results, at `cf01c2a`
    (`src` as `0df4789`). Script `scripts/wp3_2_s2b_diagnostic.py`.
- **Amendments:** none. No gate or threshold changed after a result.
- **Outcome (2026-12-12):** S2-B NOT QUALIFIED, S2-C NOT QUALIFIED, **S2-D (120 x 144) QUALIFIED** (section 7).

## 0. Final status

```text
S2-B (as predeclared) = NOT QUALIFIED: B_G3 FAIL and B_G5 FAIL; B_G1, B_G2, B_G4 PASS; B_G6 not run
  B_G1 mirror symmetry     = PASS  3.5e-15  (<= 1e-13)   C6: worst 8.9e-5, median 1.1e-6
  B_G2 switch continuity   = PASS  4.3e-15  (<= 1e-12)   C6: jump worst 4.5e-4, median 2.5e-6
  B_G3 gradient            = FAIL  L_G4 part 1.3e-14 / 1.1e-15 / 5.1e-16 PASS; near-line part 3.7e-5 (> 1e-10)
  B_G4 accuracy (L_G3)     = PASS  axis cases <= 1.8e-13; grid worst 1.99e-4 (<= 3e-4)
  B_G5 distance from C6    = FAIL  7.07e-4 (> 3e-4); 12 of 200 samples above 3e-4
  L_G6 (informational)     = all four cases within 1e-5 m and 1e-8 (worst 5.95e-6 m, 5.9e-10)
Not offered for merge (predeclaration reject_if). Production on main is unchanged.
```

## 1. What the change does

`_kernel` took the azimuth axis `e1 = z x seed / |z x seed|`, with `seed = x` if `|z_x| < 0.9`, else `y`. S2-B
takes `e1 = (s - (s.z) z) / |s - (s.z) z|`, the Sun direction projected on the tangent plane at the nadir, with
the exact derivative of that basis in the forward-mode gradient. Within `1e-9` rad of the Sun line the C6 seed is
kept.

## 2. What it fixes (B_G1, B_G2, L_G6)

- **The switch discontinuity is real and larger than the audit estimated.** Across `|z_x| = 0.9`, the C6 sum
  jumps by a median of 2.5e-6 and at worst 4.5e-4 of `|g|` (50 cases, 1 mm either side). With the new basis the
  residual after the linear term is 4.3e-15: the sum is continuous.
- **The out-of-plane error is gone.** The exact acceleration lies in the plane of the spacecraft and Sun
  directions. C6 has an out-of-plane component of median 1.1e-6 and worst 8.9e-5 of `|g|`; the new rule has
  3.5e-15.
- **L_G6 passes in all four cases** (it failed in three as predeclared for S2: 1.56e-5, 1.03e-5, 1.06e-5 m).
  Worst position difference now 5.95e-6 m, Phi 5.9e-10. This supports L_G6-A's reading that the S2 path floor
  came from the discrete rule; the seed switch was a part of it.

## 3. Why it is not qualified

### 3.1 B_G5: the new rule is not more accurate everywhere

Exploratory diagnostic (`results/wp3_2_s2b_diagnostic.json`): for the 12 samples where the two rules differ
most, each rule was compared with the test's independent adaptive cap integral.

| sample | altitude km | Sun–nadir deg | new vs C6 | new vs reference | C6 vs reference |
|---|---|---|---|---|---|
| 41 | 2065 | 128.4 | 7.07e-4 | 4.93e-4 | 2.15e-4 |
| 186 | 2050 | 128.4 | 5.08e-4 | 5.00e-4 | 1.37e-5 |
| 48 | 2429 | 125.0 | 3.76e-4 | 5.31e-4 | 1.63e-4 |
| 145 | 2055 | 126.2 | 5.17e-4 | 3.63e-4 | 1.56e-4 |
| 17 | 1878 | 89.9 | 6.39e-4 | 2.74e-4 | 3.66e-4 |
| 44 | 418 | 108.6 | 4.74e-4 | 9.80e-5 | 3.77e-4 |

- Among these 12, the new rule exceeds 3e-4 against the reference in 4 cases, C6 in 2.
- The new rule's worst cases cluster at about 2000–2400 km with the Sun 125–129° from the nadir: the
  terminator then crosses the outer rings of the cap. Hypothesis (not tested): with the nodes mirror-symmetric
  about the Sun plane, every ring meets the terminator at the same azimuth phase, so the kink errors of the
  rings add coherently; C6's unrelated basis spread that phase and partly averaged the error.
- **C6 itself exceeds the 3e-4 materiality requirement** in 2 of these samples (3.66e-4, 3.77e-4). L_G3(c)
  checks only a 21-point grid (worst 1.99e-4 for the new rule) and did not see either rule's worst case. This
  is a new finding about S2's accuracy gate, independent of S2-B.

### 3.2 B_G3: rounding near the Sun line

Production gradient vs complex step, against the angle α between the spacecraft and the Sun line:

| α (rad) | 1e-6 | 4e-6 | 1e-5 | 5e-5 | 1e-4 | 2e-4 | 1e-3 | 6e-3 |
|---|---|---|---|---|---|---|---|---|
| relative difference | 2–4e-5 | 4e-7–1e-6 | 1–4e-7 | ~1e-8 | ~1e-9 | ~1e-11 | ~3e-11 | 1e-12 |

The difference grows roughly as eps/α²: the basis derivative grows as 1/α and its contributions cancel across
the nodes. It is a conditioning effect, not a derivation error (the L_G4 part on 200 generic samples agrees to
1.3e-14). Both the production and the reference compute `e1` from a transverse component of relative size α, so
this test cannot tell which of the two carries the error. At 2000 km altitude α < 1e-5 is a strip about 37 m wide
around the Sun line, crossed in about 0.06 s per pass (estimate), so the effect on the STM is small, but the predeclared 1e-10 fails.

## 4. Options for the owner (none done)

1. **Keep C6 on main (status quo).** The switch jump (up to 4.5e-4 of the LRP acceleration) and the L_G6 floor stay.
2. **Sun-aligned basis with more azimuth nodes** (for example 72 → 144). This addresses the coherent kink error
   of 3.1 and doubles the kernel cost. Node counts were out of scope here, so a new predeclaration is needed.
3. **Continuous but not Sun-aligned basis** (for example e1 from a smooth global field away from both poles of
   the field). This keeps C6's error spreading and removes the switch, but leaves the out-of-plane error.
4. **Kink-aware azimuth quadrature** (split each ring at the terminator and night-floor crossings, as the
   adaptive reference does). This is the most accurate option and the largest change. S2 put it out of scope.
5. **Separately:** the 3e-4 accuracy gate needs a denser grid (both rules exceed it). This holds for whichever
   option is chosen.

For B_G3: raising `_SUN_LINE_SIN` (for example to 1e-4) would bring the near-line rounding under 1e-9. It would
also bring back a small jump at that angle, of about α times the azimuth error (~1e-8 of `|g|`). This also needs
a decision before any rerun.

## 5. Records not changed

The S2 gate-values script `scripts/wp3_2_s2_gate_values.py` still calls `gradient_errors`, whose second value now
compares the reference with production (not with C6). Its recorded results were produced on main and stay
valid; re-running it on this branch would mislabel that value. `docs/changelog.md`,
`docs/assurance/amendment-log.md` and `assumptions-and-limits.md` item 15 are unchanged, because S2-B is not
merged.

## 6. S2-C: 144 azimuth nodes (owner option 2, 2026-12-12)

- **Predeclaration:** `configs/wp3_2_s2c_lunar_radiation_144_predeclaration.json`, committed in `f01eee4` before
  any S2-C code or number, with the amendment-log row of 2026-12-12 (B_G5 dropped, near-line gradient an open item).
- **Code and tests:** `85e16fa` (`n_phi` default 72 -> 144; slow dense test C_G4(d); near-line gradient test
  marked strict xfail with its trace row).
- **Results:** `results/wp3_2_s2c_gates.json` at `85e16fa` (clean `src`), script `scripts/wp3_2_s2c_gates.py`;
  exploratory `results/wp3_2_s2c_diagnostic.json`, written after the C_G4 result, script
  `scripts/wp3_2_s2c_diagnostic.py`.

```text
S2-C (as predeclared) = NOT QUALIFIED: C_G4 FAIL; C_G1, C_G2, C_G3 PASS; C_G6 not run
  C_G1 mirror symmetry   = PASS  3.8e-15  (<= 1e-13)
  C_G2 continuity        = PASS  6.4e-15  (<= 1e-12)
  C_G3 gradient (L_G4)   = PASS  1.3e-14 / 1.1e-15 / 3.7e-16
  C_G4 accuracy          = FAIL  (a) axis cases <= 1.8e-13, grid 1.33e-4 PASS; (d) dense worst 4.33e-4 (> 3e-4),
                                 6 of 200 samples above 3e-4, median 3.8e-6
  informational, dense   : S2-B 60 x 72 worst 8.0e-4 (12 above), C6 worst 6.75e-4 (8 above)
  informational, cost    : value 470 -> 890 us, value and gradient 1084 -> 2100 us (x1.9)
  informational, L_G6    : all four within limits (worst 9.2e-6 m, Phi 7.3e-10)
  informational, B_G3    : near-line gradient 3.7e-5, unchanged (as expected)
```

The expectation "dense worst ~1e-4..2e-4" was wrong. The exploratory diagnostic gives the reason: on the 8 worst
dense samples, more azimuth nodes do not help once n_theta = 60.

| sample | alt km | Sun–nadir deg | 60x72 | 60x144 | 60x288 | 60x576 | 120x144 | 120x288 | 240x576 |
|---|---|---|---|---|---|---|---|---|---|
| 122 | 2412 | 135.9 | 2.8e-4 | 4.3e-4 | 4.7e-4 | 4.5e-4 | 8.8e-5 | 6.3e-5 | 1.2e-5 |
| 22 | 2589 | 130.1 | 8.0e-4 | 4.0e-4 | 4.3e-4 | 4.3e-4 | 1.4e-5 | 5.1e-5 | 1.0e-5 |
| 48 | 2429 | 125.0 | 5.3e-4 | 3.7e-4 | 3.1e-4 | 3.3e-4 | 4.0e-5 | 2.6e-5 | 5.4e-6 |
| 165 | 2045 | 125.8 | 6.9e-4 | 3.4e-4 | 4.0e-4 | 4.0e-4 | 4.3e-5 | 4.5e-5 | 2.4e-6 |

- With 60 rings the error stays at 2–5e-4 for every azimuth count: it is the ring (θ) error, where the
  terminator crosses the outer rings at large altitude and Sun–nadir angles of 125–145°.
- With 120 rings and 144 azimuth nodes the worst of these 8 samples is 8.8e-5. This was not a gate and covers
  8 samples only; a 120 x 144 rule would cost about 2x the S2-C rule (about 4x C6, estimate).

Options for the owner (none done): (a) 120 x 144 with a new predeclaration (all 200 dense samples gated);
(b) keep C6 on main and record that C6 misses the 3e-4 requirement on 8 of 200 dense samples (worst 6.75e-4);
(c) the kink-aware quadrature of section 4, option 4.

## 7. S2-D: 120 rings x 144 azimuth nodes (owner option (a), 2026-12-12)

- **Predeclaration:** `configs/wp3_2_s2d_lunar_radiation_120x144_predeclaration.json`, committed in `7c555bd`
  before any S2-D change. It records that the S2-C diagnostic had already seen 120 x 144 on 8 samples, so the dense
  gate also runs on a fresh set (seed 20261213) that no rule had been evaluated on.
- **Code and tests:** `d07fcc6` (`n_theta` default 60 -> 120; dense test on both sets).
- **Results:** `results/wp3_2_s2d_gates.json` at `d07fcc6` (clean `src`), script `scripts/wp3_2_s2d_gates.py`.

```text
S2-D (as predeclared) = QUALIFIED: D_G1-D_G4 PASS; D_G6 see below
  D_G1 mirror symmetry   = PASS  4.0e-15  (<= 1e-13)
  D_G2 continuity        = PASS  1.4e-14  (<= 1e-12)
  D_G3 gradient (L_G4)   = PASS  1.4e-14 / 1.2e-15 / 3.7e-16
  D_G4 accuracy          = PASS  (a) axis cases <= 1.8e-13, grid OK; (d) seen set worst 8.77e-5, median 8.3e-7;
                                 (e) fresh set worst 8.99e-5, median 9.5e-7; 0 of 400 samples above 3e-4
  informational, dense   : S2-C 60 x 144 worst 4.33e-4 / 3.73e-4; C6 worst 6.75e-4 / 4.14e-4 (8 and 5 above 3e-4)
  informational, cost    : value 345 -> 602 us, value and gradient 869 -> 1828 us against 60 x 144 (x2.1, same run);
                           about x4 against C6 (estimate, from the S2-C run ratio x1.9)
  informational, L_G6    : all four within limits, worst 3.3e-6 m (limit 1e-5 m), Phi 5.7e-10 (limit 1e-8)
  informational, B_G3    : near-line gradient 3.7e-5, unchanged; test stays strict xfail (open owner item)
```

The expectation (dense worst about 1e-4) held: 9.0e-5 on both sets.

**L_G6 marker rule.** As fixed in the S2-B predeclaration, the three L_G6 cases that had strict xfails since
2026-11-21 now pass, so their markers were removed and the amendment log records it (2026-12-12). The assertion
and the 1e-5 m limit did not change.

**D_G6 regression (local, 2026-12-12; venv borrowed from `python_port_wp7_1`, Python 3.13.2, NumPy 2.4.3,
SciPy 1.17.1, Numba 0.65.1).**
- `test_wp3_2_lunar_radiation.py` with `LUNAR_OD_RUN_SLOW_TESTS=1`, `_transport`, `test_wp3_2_s5_replication.py`,
  `test_wp3_1_force_terms.py`, `test_phase_c6_lunar_radiation.py` and the trace-row test: 151 tests, 0 failed,
  1 strict xfail (the near-line gradient).
- `test_xfail_amendment_trace.py` strict-xfail collection: fails locally only because its subprocess sets its own
  `PYTHONPATH` and imports the sibling venv's older `lunar_od`. Run by hand with this tree's `src`: 41 strict xfails,
  0 untraced; the one stale entry is `test_wp5_2_gravity_vs_pyshtools`, which this venv cannot collect (no
  `pyshtools`). CI decides this test.
- Commit tier: 2 failures, both environmental: `test_cold_start_parallel_matches_serial` (fails identically on
  unchanged main here) and the trace collection above; 14 files not collected for missing `pyqtgraph`, `erfa` and
  `pyshtools`. None of them touches the LRP.
- `tools/check_repository.py`: PASS (597 migrated paths, 409 byte identities, 766 links). `git diff --check`: clean.

**Status:** S2-D is QUALIFIED as predeclared and offered for merge in PR #178. The near-Sun-line gradient
(B_G3 second part) stays an open owner item.
