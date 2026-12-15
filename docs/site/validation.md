# Validation

The [project status](../validation/project-status.md) page holds the current test results and
verdicts. This page explains the gates.

## Public regression gate

The [Windows workflow](../../.github/workflows/public-checks.yml) installs the
reference dependencies and package, verifies repository paths and preserved
records, builds a wheel, and runs the bounded public test set.

```powershell
python -m pip check
python tools/check_repository.py
python tools/run_public_checks.py --junitxml outputs/public-checks.xml
```

The runner redirects external data roots into empty temporary directories.
The tutorial tests cover deterministic shared noise and recovery of the known
initial state from noiseless synthetic measurements. Their metre / cm/s bounds
protect this educational case; they are not an operational accuracy requirement.

## Research regression

```powershell
python tools/run_tier.py nightly
```

This is the whole suite. It needs the SPICE kernels, two lunar gravity fields and the Git
history; a test that needs a missing kernel or field fails. GitHub runs it every night on
`main`, and two smaller tiers on each push and pull request:
[test levels and CI](../assurance/test-levels.md). The
[verification record](../validation/verification.md) covers setup, external inputs and earlier
counts. Long campaigns remain explicit manual runs.

## Independent assessment and assurance

The [2026-10-31 independent assessment](../validation/independent-assessment-2026-10-31.md)
(in Turkish) reviews physics, cross-module consistency, standards conformance and
risk; its findings marked T are reproduced by
[evidence tests](../../tests/test_assessment_evidence.py). Intended use,
requirements, the verification matrix, the risk register and the phased V&V
programme are under [assurance](../assurance/README.md); test levels and the CI
cadence are described in [test levels and CI](../assurance/test-levels.md).

The [external cross-validation](../validation/external_cross_validation.md) compares
lunar_od with pinned Orekit 13.1.9 references (dynamics, two-way range, counted Doppler)
without needing Orekit at test time.

## Documentation and release

```powershell
python -m pip install -r requirements/docs.txt
python tools/build_docs.py --strict
```

Documentation builds are checked on pull requests. Only main is deployed to
GitHub Pages. Release validation also checks a clean source extraction, package
installation/imports and the data-free example. The
[release checklist](../development/releases.md) distinguishes source previews,
library wheels and the future standalone desktop installer.
