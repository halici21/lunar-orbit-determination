# Engineering rules — lunar_od

Adopted 2026-12-04. Adapted from a peer scientific-Python project's rules to
this repository's actual layout, test levels and requirements.

## Scope and precedence

* These rules add to `.claude/CLAUDE.md` (skill routing, Graphify),
  `.github/CONTRIBUTING.md` and `docs/assurance/requirements.md`. Where a rule
  here is stricter, it applies.
* **Ratchet, not big bang.** The rules bind new code and the code a change
  touches. Do not mass-migrate existing modules as a side effect of another
  change. A migration (package split, module split, tool adoption) is its own
  owner-approved work package.
* Reproducibility contracts outrank style rules: frozen baselines, protected
  hashes and historical identities change only through the re-freeze procedure
  (REQ-SW-007).

## Language

* Talk to the owner in Turkish (see the owner's global STE100 rule).
* Code, comments, docstrings, commit messages and PR text: English.
* Existing documents keep their language (for example `docs/assurance/` is Turkish).

## Architecture

* One importable package: `src/lunar_od/`. Do not restructure it into
  `common/core/io/app` subpackages without an approved work package: the path
  manifest (`docs/development/path-migration.json`), frozen baselines and many
  study scripts depend on the current module paths.
* Logical layers; imports point downward only:

  | layer | modules | may import |
  |---|---|---|
  | common | `constants.py`, `project_paths.py`, future `units.py`, `exceptions.py` | nothing from `lunar_od` |
  | core | pure calculations: dynamics, force models, frames, measurements, estimators, filters, observability | common, core |
  | io | readers/writers: `spice_loader`, `kernel_manifest`, `gravity_model_loader`, `measurement_ingestion`, `tdm_ingestion`, `ccsds_*`, `utdf`, `reporting`, `run_provenance` | core, common |
  | app | `desktop_app/` (PyQt5), `examples/`, `studies/`, `tools/` | everything below |

* Known exception: core modules call SPICE (`spiceypy`) for ephemerides and
  frame rotations. SPICE queries count as a core dependency. Kernel loading
  (paths, `furnsh`, manifests) stays in io.
* `src/lunar_od` never imports from `desktop_app`, `examples`, `studies` or `tools`.
* No circular imports. `import-linter` is not configured yet; until it is,
  check new imports by hand (Grep, `graphify affected`).
* New code uses absolute imports (`from lunar_od.dynamics import ...`) and no
  `import *`. The existing relative imports in `src/lunar_od/__init__.py` stay.
* One responsibility per module. New modules ≲ 400 lines, functions ≲ 50 lines,
  cyclomatic complexity ≤ 10. Do not grow the large existing modules
  (`estimators.py`, `measurements.py`, `dynamics.py`, `filters.py`) with a new
  feature block: put the feature in a new module.
* New modules declare their public API in `__all__`; internal helpers start with `_`.

## No backward-compatibility layers

* When you rename or change an API, update every call site in the same change:
  `src/`, `tests/`, `examples/`, `studies/`, `desktop_app/`, `tools/`. Use
  `graphify affected` and then a Grep for the bare name (module aliases hide calls).
* No compatibility aliases, re-export shims, deprecated wrappers,
  `try/except ImportError` fallbacks for old names, or `*args/**kwargs` kept for
  old signatures.
* Not a compatibility layer, and not to be removed: reproducibility contracts.
  Examples: the historical `MU_*_M3S2` gm_de431 values, historical keys in the
  path manifest, archived records, protected hashes.
* Record breaking changes in `docs/changelog.md`.

## Units

* Internal unit system: SI (m, m/s, s, kg, rad). State it in the module docstring
  (`constants.py` is the model).
* Name the time scale of every epoch (TDB/ET, TT, UTC, TAI) in the variable name
  or the docstring.
* Convert only at boundaries: SPICE output (km, km/s), tracking-data ingestion
  (TDM, UTDF, CCSDS), configuration input, and output/display. Core calculations
  never convert.
* New conversions go through `src/lunar_od/units.py` (create it on first need,
  common layer). Each conversion function has a test against a cited reference
  value (NIST SP 811; IERS/IAU documents for time and angle).
* No magic numbers: physical and numerical constants live in `constants.py` with
  the unit in the name (`R_MOON_M`, `MU_MOON_M3S2`) and a source comment.

## Code quality

* ruff and mypy are not configured yet (REQ-SW-005, WP7.5). Do not add their
  configuration as a side effect of another change. Until then, type new code
  fully; arrays are `numpy.typing.NDArray[np.float64]`.
* Parameters are frozen dataclasses validated on creation (`__post_init__`).
  Never mutate an input array unless the function name ends in `_inplace`.
  Numba kernels take plain floats and arrays; validate at their Python wrapper.
* Errors: new error types derive from one base class in
  `src/lunar_od/exceptions.py` (create it on first need). No bare `except`. No
  silent fallback values: fail closed with a clear message.
* Use `logging`, not `print`, inside `src/lunar_od`. `print` is allowed only for
  the final output of scripts in `studies/`, `examples/` and `tools/`.
* No dead or commented-out code in commits. No TODO without a GitHub issue link.

## Tests

* pytest. Every test file has its level in `tests/levels.py` (L0 analytic …
  L7 contract/negative) and the resource markers it needs (`spice`, `gravity`,
  `qt`, `numba`, `slow`, …); `--strict-markers` is on.
* Test the physics: analytical benchmarks with cited sources, invariants
  (energy/Jacobi constant, symmetry, STM determinant and symplecticity),
  limits, finite-difference derivative checks (L1), step-size and tolerance
  convergence, golden records (L6).
* Compare floats with `numpy.testing.assert_allclose` or `pytest.approx`. Every
  tolerance has a comment that says where the number comes from (float64
  round-off, FD truncation, oracle accuracy, integrator tolerance).
* Keep SPICE- and kernel-dependent code thin; test the pure core without
  kernels. Kernel-backed L2+ tests fail, not skip, when kernels are missing
  (REQ-SW-003). Mark expensive runs `slow`.
* Tests are order-independent (REQ-SW-004).
* Never loosen a tolerance, delete or skip a test, or update a frozen hash to
  make a run pass without telling the owner why.
* Coverage: critical modules ≥ 80 % (REQ-SW-005); target ≈ 90 % for new core modules.

## Sources and bibliography

* Every equation, model and algorithm cites its source in the docstring:
  author, year, title, equation or section, DOI. Usual sources here: Moyer
  (DESCANSO 2), Tapley–Schutz–Born, Montenbruck–Gill, Vallado, Thornton–Border,
  DSN 810-005, IERS Conventions, NAIF SPICE documentation.
* The docstring cites a key from `docs/references.bib`. The file does not exist
  yet: create it with the first new citation and add each new key there.
* Never invent a citation. Mark a source you cannot verify `UNVERIFIED` and tell
  the owner.
* Code adapted from outside (GitHub, documentation, Stack Overflow, paper code):
  header comment with URL, version or commit, license, and what changed. Put the
  license text in `LICENSES/`, add it to `license-files` in `pyproject.toml`,
  and list it in `THIRD_PARTY_NOTICES.md` (create it on first need; include
  ERFA and pyTMD). Check license compatibility (GPL obligations, CC BY-SA
  attribution) against the project's MIT license.
* Non-obvious design decisions get a short ADR in `docs/adr/NNNN-title.md`.

## Precedence over minimal-code modes

* These rules are explicitly requested scope. Ponytail, karpathy-guidelines or
  any "lazy"/minimal mode must NOT drop: tests per the Tests section, docstrings
  with units and sources, unit conversions at boundaries, the exception rules,
  or type hints.
* Minimal means no unrequested features, options, abstractions or
  dependencies — not fewer tests or less documentation.

## Reproducibility

* Dependencies: core in `requirements.txt`, profiles in `requirements/`. Anything
  that feeds the thesis or a paper runs on the pinned profile
  (`requirements/windows.txt`).
* Seed all randomness. Every result set saves config, git commit and dirty
  state, seeds, kernel manifest (SHA-256) and package versions (REQ-SW-001,
  `run_provenance.py`).

## Workflow

* Before writing code, detect the installed versions (Python, NumPy, SciPy,
  spiceypy, Numba, PyQt5) and check that version's documentation.
* Route to the project skills first (`.claude/CLAUDE.md`).
* Minimal, surgical changes. State assumptions. Define how success is verified
  before you start.
* After changes run: `python tools/check_repository.py`, the focused tests,
  the matching tier (`python tools/run_tier.py commit`, `pr` for kernel-backed
  work), `git diff --check`; ruff and mypy once they are configured. Report the
  results to the owner in 2–5 lines.
