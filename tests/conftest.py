"""Phase 17-HARDEN: pin every test import to THIS worktree (FA-06).

The worktree-local ``pyproject.toml`` stops pytest from reading the workspace-root
ini (whose ``pythonpath`` pointed at the sibling ``python_port`` checkout).
This conftest restores the two import roots that ini used to provide, but for
this worktree: the repository root first, then ``desktop_app``.
"""

from __future__ import annotations

import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
for _path in (_ROOT / "studies" / "phase17" / "scripts", _ROOT / "desktop_app", _ROOT):        # inserted in reverse: ROOT ends first
    _entry = str(_path)
    if _entry in sys.path:
        sys.path.remove(_entry)
    sys.path.insert(0, _entry)

# HARDEN-D12 / Phase C4-I / WP7.3: the external campaign module is imported through
# the guarded loader (it prepends a sibling checkout to sys.path before importing
# lunar_od), on DE421 (it samples its Earth table at import time and is a DE421-era
# record generator).  WP7.3 (TST-05) moved this out of conftest import time into
# _start_session_state(), called from pytest_sessionstart: it runs once per session
# (and per xdist worker) before collection, which imports phase17_r1m_core and
# through it the campaign.  A fixture cannot run before collection.  A missing
# campaign is the only quiet skip.
from lunar_od.project_paths import campaign_root as _campaign_root  # noqa: E402
from lunar_od.project_paths import import_campaign_module as _import_campaign  # noqa: E402

_CAMPAIGN_SCRIPTS = _campaign_root() / "06_scripts"


def _import_campaign_on_de421():
    """Import the campaign module on DE421 and put the environment back as it was."""
    import os as _os

    from lunar_od.spice_loader import PLANETARY_EPHEMERIS_ENV as _EPH_ENV

    if not (_CAMPAIGN_SCRIPTS / "od_gravity_covariance_campaign.py").is_file():
        return None
    for _path in (_CAMPAIGN_SCRIPTS, _ROOT / "examples"):
        if str(_path) not in sys.path:
            sys.path.append(str(_path))
    _eph_old = _os.environ.get(_EPH_ENV)
    _os.environ[_EPH_ENV] = "DE421"
    try:
        return _import_campaign()
    finally:
        if _eph_old is None:
            _os.environ.pop(_EPH_ENV, None)
        else:
            _os.environ[_EPH_ENV] = _eph_old


# The campaign module imported at session start; campaign_module returns this object,
# not whatever sys.modules holds later (test_harden_mutants puts a stand-in there).
_SESSION_CAMPAIGN = [None]


def _session_campaign_module():
    """The campaign module imported by _start_session_state(), or None."""
    return _SESSION_CAMPAIGN[0]


def _start_session_state():
    """The documented session baseline: campaign imported on DE421, default kernel pool loaded.

    Tests may rely on the default pool being furnished; the pool guards below restore
    it after any test or module that changes it (tests/spice_pool.py).
    """
    from lunar_od.spice_loader import load_spice_kernels

    _SESSION_CAMPAIGN[0] = _import_campaign_on_de421()
    try:
        load_spice_kernels()
    except FileNotFoundError:
        pass


import os  # noqa: E402

import pytest  # noqa: E402

# Desktop motion is off in tests unless a test switches it on (styles.motion), so no
# assertion depends on animation timing or on the machine's Windows animation setting.
os.environ.setdefault("LUNAR_OD_MOTION", "0")


@pytest.fixture(scope="module")
def de421_ephemeris():
    """Phase C4-I: run a module that reproduces a DE421-era frozen record on DE421.

    The production default planetary ephemeris is DE440 since C4-I.  Records
    computed before it (MATLAB fixtures, campaign golden values) stay valid
    for the ephemeris they were computed with, so the modules that reproduce
    them select DE421 through the environment variable (which every
    ``load_spice_kernels`` call, including the study scripts', honours) and
    restore the default afterwards.
    """
    from lunar_od.spice_loader import PLANETARY_EPHEMERIS_ENV, load_spice_kernels

    old = os.environ.get(PLANETARY_EPHEMERIS_ENV)
    os.environ[PLANETARY_EPHEMERIS_ENV] = "DE421"
    try:
        load_spice_kernels()
    except FileNotFoundError:
        pass
    yield
    if old is None:
        os.environ.pop(PLANETARY_EPHEMERIS_ENV, None)
    else:
        os.environ[PLANETARY_EPHEMERIS_ENV] = old
    try:
        load_spice_kernels()
    except FileNotFoundError:
        pass


# --- WP7.3 (REQ-SW-004, TST-05): the SPICE kernel pool is shared state --------
# Every test and every module gets the pool it started with back, so a test that
# furnishes a selective set (tests/spice_pool.furnish_only) cannot leak it into a
# later test in any order.
def _pool_snapshot():
    try:
        from tests import spice_pool
        return spice_pool, spice_pool.snapshot()
    except ImportError:  # spiceypy missing: nothing to guard
        return None, None


@pytest.fixture(autouse=True, scope="module")
def _spice_pool_module_guard():
    module, saved = _pool_snapshot()
    yield
    if module is not None:
        module.restore(saved)


@pytest.fixture(autouse=True)
def _spice_pool_test_guard():
    module, saved = _pool_snapshot()
    yield
    if module is not None:
        module.restore(saved)


@pytest.fixture
def spice_pool():
    """tests/spice_pool.py for tests that need a selective pool (``spice_pool.furnish_only``)."""
    from tests import spice_pool as module

    return module


@pytest.fixture(scope="session")
def campaign_module():
    """The external campaign module, imported on DE421 at session start; skips when absent."""
    module = _session_campaign_module()
    if module is None:
        pytest.skip("external od_covariance_campaign scripts not present")
    return module


def _campaign_state_guard():
    from tests import campaign_state

    module = _session_campaign_module()
    saved = None if module is None else campaign_state.snapshot(module)
    yield
    if module is not None:
        campaign_state.restore(module, saved)


@pytest.fixture(autouse=True, scope="module")
def _campaign_module_state_module_guard():
    """Undo rebinding of campaign module globals after every module (tests/campaign_state.py).

    Module-scoped fixtures run campaign worker ``_init()`` functions, which install the
    legacy Earth guard on the shared module; without this restore, later tests that
    read the legacy Earth table fail.
    """
    yield from _campaign_state_guard()


@pytest.fixture(autouse=True)
def _campaign_module_state_test_guard():
    """Undo rebinding of campaign module globals after every test (tests/campaign_state.py)."""
    yield from _campaign_state_guard()


# --- Test-run record for the desktop Arşiv › Test koşuları tab ---------------
# One small JSON per pytest session in results/test_runs/ (gitignored). It never
# affects the run: any failure here is swallowed. LUNAR_OD_RECORD_TESTS=0 skips it.
import time as _time

_SESSION_STARTED = [None]


def pytest_sessionstart(session):
    _SESSION_STARTED[0] = (_time.time(), _time.perf_counter())
    _start_session_state()


def pytest_sessionfinish(session, exitstatus):
    import os
    if os.environ.get("LUNAR_OD_RECORD_TESTS", "1") == "0" or hasattr(session.config, "workerinput"):
        return
    try:
        import json
        import subprocess
        from datetime import datetime, timezone

        reporter = session.config.pluginmanager.get_plugin("terminalreporter")
        stats = getattr(reporter, "stats", {}) if reporter else {}
        count = lambda key: sum(1 for r in stats.get(key, ()) if getattr(r, "when", "call") in ("call", "setup", "teardown"))

        def git(*args):
            out = subprocess.run(["git", *args], cwd=_ROOT, capture_output=True, text=True, timeout=5)
            return out.stdout.strip() if out.returncode == 0 else ""

        started_wall, started = _SESSION_STARTED[0] or (_time.time(), _time.perf_counter())
        record = {
            "schema": "lunar-od-test-run-v1", "source": "local",
            "started_at": datetime.fromtimestamp(started_wall, timezone.utc).isoformat(),
            "finished_at": datetime.now(timezone.utc).isoformat(),
            "duration_s": round(_time.perf_counter() - started, 1),
            "exit_status": int(exitstatus),
            "passed": count("passed"), "failed": count("failed"), "skipped": count("skipped"),
            "errors": count("error"), "xfailed": count("xfailed"), "xpassed": count("xpassed"),
            "collected": getattr(session, "testscollected", None),
            "args": [str(a) for a in session.config.invocation_params.args][:40],
            "commit": git("rev-parse", "HEAD"), "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(git("status", "--porcelain", "--untracked-files=no")),
            "python": sys.version.split()[0],
            "tier": os.environ.get("LUNAR_OD_TEST_TIER") or None,
            "levels": dict(getattr(session.config, "_lunar_od_level_counts", None) or {}),
            "failures": [r.nodeid for key in ("failed", "error") for r in stats.get(key, ())][:100],
        }
        folder = _ROOT / "results" / "test_runs"
        folder.mkdir(parents=True, exist_ok=True)
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        (folder / f"local_{stamp}_{os.getpid()}.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
    except Exception:
        pass


# --- WP7.1 verification levels (REQ-SW-002/003) -------------------------------
# Every test gets exactly one level marker and its resource markers from the
# central table tests/levels.py; no test file carries them.  A `spice` test at
# L2+ FAILS when the kernels are missing (REQ-SW-003); --require-kernels extends
# that to every `spice` test (the kernel-backed CI tiers pass it).
from tests import levels as _levels  # noqa: E402
from tests import reference_platform as _reference_platform  # noqa: E402
from tests.slow import SLOW_ATTRIBUTE as _SLOW_ATTRIBUTE  # noqa: E402

_STRICT_LEVELS_ENV = "LUNAR_OD_STRICT_LEVELS"
_KERNEL_STATUS: list = []  # [None] when the kernels are present, [message] when not


def pytest_addoption(parser):
    group = parser.getgroup("lunar-od verification levels")
    group.addoption("--require-kernels", action="store_true", default=False,
                    help="fail (not skip) every `spice` test when the SPICE kernels are missing")
    group.addoption("--strict-levels", action="store_true", default=False,
                    help="refuse to run when a collected test has no level or more than one "
                         f"(also {_STRICT_LEVELS_ENV}=1)")
    group.addoption("--reference-platform", action="store_true", default=False,
                    help="fail (not skip) every `reference_platform` test when this machine is not "
                         "the reference platform of tests/reference_platform.py")


def _kernel_problem():
    """None when the DE440 and DE421 kernel sets resolve; otherwise the reason."""
    if not _KERNEL_STATUS:
        try:
            from lunar_od.spice_loader import required_kernel_paths

            for ephemeris in ("DE440", "DE421"):
                required_kernel_paths(ephemeris=ephemeris)
            _KERNEL_STATUS.append(None)
        except (FileNotFoundError, ImportError, ValueError) as exc:
            _KERNEL_STATUS.append(str(exc).strip())
    return _KERNEL_STATUS[0]


def _is_slow(item):
    for owner in (getattr(item, "obj", None), getattr(item, "cls", None)):
        if owner is not None and getattr(owner, _SLOW_ATTRIBUTE, False):
            return True
    return False


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(session, config, items):
    """Apply the level and resource markers before `-m` selection sees the items."""
    unclassified, conflicting = {}, []
    for item in items:
        explicit = {m.name for m in item.iter_markers() if m.name in _levels.LEVELS}
        row = _levels.classify(item.nodeid)
        resources = set(row[1]) if row else set()
        if len(explicit) > 1:
            conflicting.append(f"{item.nodeid}: {sorted(explicit)}")
            continue
        if explicit:
            level = explicit.pop()
        elif row is not None:
            level = row[0]
            item.add_marker(getattr(pytest.mark, level))
        else:
            unclassified.setdefault(item.nodeid.split("::", 1)[0], 0)
            unclassified[item.nodeid.split("::", 1)[0]] += 1
            level = None
        if _is_slow(item):
            resources.add("slow")
        for name in sorted(resources):
            item.add_marker(getattr(pytest.mark, name))
        if level in _levels.KERNEL_FAIL_CLOSED_LEVELS and "spice" in resources:
            item.add_marker(getattr(pytest.mark, _levels.REQUIRES_KERNELS))
    config._lunar_od_unclassified = unclassified
    config._lunar_od_conflicting = conflicting
    strict = config.getoption("--strict-levels") or os.environ.get(_STRICT_LEVELS_ENV, "") == "1"
    if strict and (unclassified or conflicting):
        raise pytest.UsageError(_levels_problem_text(unclassified, conflicting))


def _levels_problem_text(unclassified, conflicting):
    lines = []
    if unclassified:
        lines.append("WP7.1: test files without a verification level; add one row each to "
                     "FILE_LEVELS in tests/levels.py:")
        for path, count in sorted(unclassified.items()):
            lines.append(_levels.suggested_row(path.rsplit("/", 1)[-1]) + f"  # {count} tests")
    if conflicting:
        lines.append("WP7.1: tests with more than one level marker (keep exactly one):")
        lines.extend("    " + entry for entry in conflicting)
    return "\n".join(lines)


def _selected_by_markexpr(config, names):
    """Whether the run's -m expression would select a test carrying ``names``."""
    expression = config.getoption("markexpr", "") or ""
    if not expression:
        return True
    try:
        from _pytest.mark.expression import Expression

        return Expression.compile(expression).evaluate(lambda name, **_: name in names)
    except Exception:  # private API moved: err on the side of failing closed
        return True


@pytest.hookimpl(hookwrapper=True)
def pytest_make_collect_report(collector):
    """REQ-SW-003 for module-level skips: a whole kernel file skipped at import is a failure too.

    ``pytest.skip(..., allow_module_level=True)`` happens before any item exists, so the
    setup check below never sees it. A skipped module whose table row is a ``spice`` file
    at L2+ (or any ``spice`` file under --require-kernels) becomes a collection failure
    when the kernels are missing and the run's -m expression would have selected it.
    """
    outcome = yield
    report = outcome.get_result()
    if report.outcome != "skipped" or not isinstance(collector, pytest.Module):
        return
    row = _levels.classify(collector.nodeid)
    if row is None or "spice" not in row[1]:
        return
    level, resources = row
    names = {level, *resources}
    fail_closed = level in _levels.KERNEL_FAIL_CLOSED_LEVELS
    if fail_closed:
        names.add(_levels.REQUIRES_KERNELS)
    config = collector.config
    if not (fail_closed or config.getoption("--require-kernels")):
        return
    problem = _kernel_problem()
    if problem is None or not _selected_by_markexpr(config, names):
        return
    report.outcome = "failed"
    report.longrepr = ("REQ-SW-003: this SPICE test module must not skip; the kernels are missing "
                       "(set LUNAR_OD_KERNEL_DIR, or run tools/fetch_kernels.py). " + problem.replace("\n", " "))


def pytest_collection_finish(session):
    counts = {}
    for item in session.items:
        for marker in item.iter_markers():
            if marker.name in _levels.LEVELS:
                counts[marker.name] = counts.get(marker.name, 0) + 1
                break
    session.config._lunar_od_level_counts = counts


def _gravity_problem():
    from lunar_od.project_paths import GRAVITY_FIELD_FILES, gravity_field_path

    missing = [str(gravity_field_path(name)) for name in GRAVITY_FIELD_FILES
               if not gravity_field_path(name).is_file()]
    return "missing " + ", ".join(missing) if missing else None


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_setup(item):
    if item.get_closest_marker("gravity") is not None:
        problem = _gravity_problem()
        if problem is not None:
            pytest.fail("REQ-SW-003: this gravity-field test must not skip; a gravity-field file is missing "
                        "(set LUNAR_OD_GRAVITY_ROOT, or run tools/fetch_gravity.py). " + problem, pytrace=False)
    if item.get_closest_marker(_reference_platform.MARKER) is not None:
        problem = _reference_platform.reference_platform_problem()
        if problem is not None:
            message = ("WP7.1: this gate replay's recorded verdict holds only on the reference platform "
                       "(tests/reference_platform.py); here " + problem)
            if item.config.getoption("--reference-platform"):
                pytest.fail(message, pytrace=False)
            pytest.skip(message)
    needs = item.get_closest_marker(_levels.REQUIRES_KERNELS) is not None or (
        item.config.getoption("--require-kernels") and item.get_closest_marker("spice") is not None)
    if needs:
        problem = _kernel_problem()
        if problem is not None:
            pytest.fail("REQ-SW-003: this SPICE test must not skip; the kernels are missing "
                        "(set LUNAR_OD_KERNEL_DIR, or run tools/fetch_kernels.py). "
                        + problem.replace("\n", " "), pytrace=False)


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    counts = getattr(config, "_lunar_od_level_counts", None)
    if counts:
        text = ", ".join(f"{_levels.LEVELS[name]} {name} {counts[name]}"
                         for name in _levels.LEVELS if counts.get(name))
        terminalreporter.write_line(f"verification levels selected: {text}")
    problem = _levels_problem_text(getattr(config, "_lunar_od_unclassified", {}),
                                   getattr(config, "_lunar_od_conflicting", []))
    if problem:
        terminalreporter.section("unclassified tests (WP7.1)", sep="-", yellow=True)
        terminalreporter.write_line(problem)
