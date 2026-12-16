# Contributing

See the [maintenance and verification tiers](../docs/development/maintenance.md)
for dependency-update review, the library platform matrix and release gates.

Use main as the current development base. Keep changes focused and describe
their purpose, affected behavior, commands run and required external data.
Use a small pull request for review. Report a vulnerability as the
[security policy](SECURITY.md) says, not in a public issue.

`main` is the integration branch. Use a short-lived branch for a focused change;
merge after required CI checks, then delete the merged branch. The
[roadmap](../docs/roadmap.md) gives concrete acceptance criteria for open work. Use the
scientific-inconsistency issue form for model/result discrepancies and the bug
form for installation or application behavior.

`main` advances [version by version](../docs/development/releases.md#version-by-version).
Add an entry under `## Unreleased` in the [changelog](../docs/changelog.md) in the same
pull request.

## Set up

Install the validated Windows environment using setup_windows.cmd, or follow
[the quickstart](../docs/windows-quickstart.md). The exact dependency profile is
[requirements/windows.txt](../requirements/windows.txt).

For a library development environment, run `python -m pip install -e .`
and `python -m pip install -r requirements/dev.txt`. The pinned Windows
profile includes the desktop dependencies. See [repository layout and artifact
policy](../docs/development/repository-layout.md).

## Before sharing changes

    python -m pip check
    python tools/check_repository.py
    python -m pytest -p tests.desktop_preferences -ra
    python tools/run_public_checks.py --junitxml outputs/public-checks.xml
    git diff --check

Public checks deliberately isolate external data. For scientific changes, run
the relevant qualification tests/campaigns as well. Follow the repository's
[project instructions](../.claude/CLAUDE.md), regression plan and numerical contracts.
Do not loosen an assertion or update a frozen hash simply to make tests pass.

For UI work, keep long calculations off the UI thread, preserve typed settings,
source identity and stored epochs, and exercise cancellation/error paths.
Process completion and operational success must remain distinct. When a page changes on
purpose, look at `python tools/capture_desktop_pages.py --check`, then replace the
[captures](../docs/images/README.md) with `--update` in the same change.

## Files and evidence

Keep kernels, high-degree gravity data, virtual environments, caches, local runs,
logs and private documents out of Git. Do not delete or relocate committed
scientific evidence or preserved archives as cosmetic cleanup: verify references
and provenance before proposing such a change.

Add a saved config, seed, code identity and input provenance for claimed numerical
results. State missing inputs and qualification limits explicitly.

A pull request that closes a phase gate, changes a main verdict or publishes a release also
[updates the home page](../docs/development/maintenance.md#keep-the-home-page-current): the
README status table and the project status page.

## Report a problem

Use [GitHub Issues](https://github.com/halici21/lunar-orbit-determination/issues).
Include Python/OS versions, commit or tag, entry point, expected/actual behavior,
the command and relevant error text. Share a minimal config and public/synthetic
fixture where possible; remove credentials and private paths from attachments.

## Releases

Documentation changes should pass `python tools/build_docs.py --strict` after
installing `requirements/docs.txt`. Tutorial/gallery regeneration is explicit;
see the [gallery source trail](../docs/research/results-gallery.md).

Follow the [release and DOI procedure](../docs/development/releases.md).

Source prereleases require a passing public CI gate and a clean Windows setup
check. They require Python 3.13 and external kernels for SPICE-backed runs.
The source archive does not contain a standalone EXE, local result data or Git
history. A binary desktop distribution needs separate QProcess/backend packaging
qualification before release.
