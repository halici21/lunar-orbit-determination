"""WP7.3 (REQ-SW-004, TST-05/TST-07): contracts that keep the suite order independent.

Predeclaration: studies/phase17/configs/wp7_3_test_hygiene_predeclaration.json.

* No test body clears the shared SPICE kernel pool; selective pools go through
  ``tests/spice_pool.py``, and conftest guards restore the pool after every test
  and module (T1).
* ``tests/conftest.py`` changes no SPICE pool, environment or import state when
  it is imported (T2).
* Timed speed checks carry the ``benchmark`` marker and stay out of the commit
  and PR tiers (T3).
* Every test that reads a frozen ``studies/phase17/results/*.json`` record is
  classified ``golden`` (T4).
"""
from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

import pytest

from tests import levels

ROOT = Path(__file__).resolve().parents[1]
TESTS = ROOT / "tests"
sys.path.insert(0, str(ROOT / "tools"))
import run_tier  # noqa: E402

sys.path.remove(str(ROOT / "tools"))


def _test_files():
    return sorted(TESTS.glob("test_*.py"))


# ----------------------------------------------------------------------------
# T1: no kclear() in test bodies
# ----------------------------------------------------------------------------
def _real_kclear_calls(tree):
    """Call sites ``<something>.kclear()`` that are not inside a lambda (stubs)."""
    lambdas = {id(n) for lam in ast.walk(tree) if isinstance(lam, ast.Lambda) for n in ast.walk(lam)}
    out = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == "kclear" and id(node) not in lambdas):
            out.append(node.lineno)
    return out


def test_no_test_file_clears_the_spice_pool_directly():
    offenders = []
    for path in _test_files():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        offenders += [f"{path.name}:{line}" for line in _real_kclear_calls(tree)]
    assert offenders == [], ("use tests/spice_pool.py (furnish_only / restore) instead of "
                             "spiceypy.kclear() in a test: " + ", ".join(offenders))


# ----------------------------------------------------------------------------
# T2: conftest does nothing to SPICE, the environment or imports at import time
# ----------------------------------------------------------------------------
_FORBIDDEN_AT_IMPORT = {"load_spice_kernels", "_load_kernels", "import_campaign_module", "_import_campaign",
                        "furnsh", "kclear"}


def _top_level_calls(tree):
    """Names called by statements that run at module import (not inside def/class bodies)."""
    names = []
    for stmt in tree.body:
        if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        for node in ast.walk(stmt):
            if isinstance(node, ast.Call):
                f = node.func
                names.append(f.id if isinstance(f, ast.Name) else getattr(f, "attr", ""))
            if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Attribute) \
                    and node.value.attr == "environ" and isinstance(node.ctx, ast.Store):
                names.append("os.environ[...] =")
    return names


def test_conftest_changes_no_spice_or_environment_state_at_import():
    tree = ast.parse((TESTS / "conftest.py").read_text(encoding="utf-8"))
    bad = [n for n in _top_level_calls(tree) if n in _FORBIDDEN_AT_IMPORT or n == "os.environ[...] ="]
    assert bad == [], f"conftest does this at import time: {bad}"


# ----------------------------------------------------------------------------
# T3: timed speed checks are benchmarks
# ----------------------------------------------------------------------------
_BENCH = "tests/test_pytest_numba_benchmarks.py::"
SPEED_TESTS = (_BENCH + "test_numba_position_observables_speed_up",
               _BENCH + "test_numba_geometric_range_rate_observables_speed_up")
PARITY_TESTS = (_BENCH + "test_numba_position_observables_match_the_python_loop",
                _BENCH + "test_numba_geometric_range_rate_observables_match_the_python_loop")


def test_benchmark_is_a_registered_resource_marker():
    assert "benchmark" in levels.RESOURCES


@pytest.mark.parametrize("nodeid", SPEED_TESTS)
def test_speed_tests_are_benchmarks(nodeid):
    row = levels.classify(nodeid)
    assert row is not None and "benchmark" in row[1]


@pytest.mark.parametrize("nodeid", PARITY_TESTS)
def test_parity_tests_are_not_benchmarks(nodeid):
    row = levels.classify(nodeid)
    assert row is not None and "benchmark" not in row[1]


def test_benchmark_test_bodies_are_the_only_timed_tests():
    """A test that reads a clock and asserts on it must be a benchmark (by function source)."""
    timed = []
    for path in _test_files():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
                src = ast.get_source_segment(path.read_text(encoding="utf-8"), node) or ""
                if re.search(r"perf_counter\(|time\.time\(|_best_time\(", src):
                    nodeid = f"tests/{path.name}::{node.name}"
                    row = levels.classify(nodeid)
                    if row is None or "benchmark" not in row[1]:
                        timed.append(nodeid)
    assert timed == [], f"timed tests without the benchmark marker: {timed}"


@pytest.mark.parametrize("tier", ["commit", "pr"])
def test_commit_and_pr_tiers_exclude_benchmarks(tier):
    assert "not benchmark" in run_tier.TIERS[tier][0]


def test_random_order_tier_runs_pytest_randomly_with_a_seed():
    command = run_tier.command_for("random", ["--randomly-seed=20261206"])
    assert "randomly" in command and "-p" in command
    assert "not benchmark" in run_tier.TIERS["random"][0]


# ----------------------------------------------------------------------------
# T4: tests that read frozen study result JSON are golden
# ----------------------------------------------------------------------------
_RESULTS_JSON = re.compile(r"""["']results["']\s*/\s*["'][^"']+\.json["']|phase17/results/[^"'\s]+\.json""")


def _result_json_readers(path):
    text = path.read_text(encoding="utf-8")
    tree = ast.parse(text)
    constants = set()
    for stmt in tree.body:
        if isinstance(stmt, ast.Assign):
            seg = ast.get_source_segment(text, stmt) or ""
            if _RESULTS_JSON.search(seg) or ("ARTIFACTS" in seg and '"results"' in seg):
                constants |= {t.id for t in stmt.targets if isinstance(t, ast.Name)}
    readers = []
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
            body = "\n".join(ast.get_source_segment(text, s) or "" for s in node.body)
            uses_constant = any(re.search(rf"\b{re.escape(c)}\b", body) for c in constants)
            # a path built under tmp_path is a scratch file, not the frozen record
            literal = any(_RESULTS_JSON.search(line) for line in body.splitlines() if "tmp_path" not in line)
            reads_json = "json" in body and ("read_text" in body or "json.load" in body)
            if (uses_constant or literal) and reads_json:
                readers.append(node.name)
    return readers


def test_every_study_result_json_reader_is_golden():
    wrong = []
    for path in _test_files():
        if path.name == Path(__file__).name:
            continue
        for name in _result_json_readers(path):
            matches = [k for k in _node_ids(path, name)]
            for nodeid in matches:
                row = levels.classify(nodeid)
                if row is None or row[0] != "golden":
                    wrong.append(nodeid)
    assert wrong == [], f"reads studies/phase17/results JSON but is not golden: {wrong}"


def _node_ids(path, function_name):
    """Node ids of ``function_name`` in ``path`` (module level or inside one class)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == function_name:
            out.append(f"tests/{path.name}::{function_name}")
        if isinstance(node, ast.ClassDef):
            for item in node.body:
                if isinstance(item, ast.FunctionDef) and item.name == function_name:
                    out.append(f"tests/{path.name}::{node.name}::{function_name}")
    return out


GOLDEN_NODES = (
    "tests/test_harden_boundaries.py::test_range_jacobian_root_cause_evidence_is_consistent",
    "tests/test_harden_boundaries.py::test_historical_cross_measurement_record_and_its_superseded_linear_earth",
    "tests/test_harden_d23_counted_doppler_earth.py::test_committed_population_qualification_is_reported_strictly",
    "tests/test_kp1_alternative_k.py::test_committed_campaign_gates_and_decision_are_consistent",
    "tests/test_kp2_m3_recovery.py::test_committed_campaign_evidence_is_internally_consistent",
)


@pytest.mark.parametrize("nodeid", GOLDEN_NODES)
def test_predeclared_result_record_tests_are_golden(nodeid):
    assert levels.classify(nodeid)[0] == "golden"


# ----------------------------------------------------------------------------
# T5: test_harden_mutants runs without the campaign (PR tier)
# ----------------------------------------------------------------------------
def test_harden_mutants_is_campaign_independent_and_in_the_pr_tier():
    level, resources = levels.classify("tests/test_harden_mutants.py::test_mutant_d_stm_c_order_is_detected")
    assert level == "contract_negative" and "campaign" not in resources and "spice" in resources
    equivalence = levels.classify(
        "tests/test_harden_mutants.py::test_campaign_stand_in_matches_the_real_campaign_module")
    assert "campaign" in equivalence[1]
    source = (TESTS / "test_harden_mutants.py").read_text(encoding="utf-8")
    assert "pytestmark = pytest.mark.skipif" not in source


# ----------------------------------------------------------------------------
# T8 (found by the T-random acceptance runs): campaign module globals and identity
# ----------------------------------------------------------------------------
def test_campaign_state_restores_rebound_added_and_removed_globals():
    import types

    from tests import campaign_state

    module = types.ModuleType("fake_campaign")
    module.get_earth_pos = original = lambda t: t
    module.removed_later = 1
    saved = campaign_state.snapshot(module)

    def _blocked(*_a, **_k):
        raise RuntimeError("blocked")

    module.get_earth_pos = _blocked
    module.added_later = 2
    del module.removed_later
    assert campaign_state.restore(module, saved) is True
    assert module.get_earth_pos is original and module.removed_later == 1
    assert not hasattr(module, "added_later")
    assert campaign_state.restore(module, saved) is False


def _autouse_fixture_bodies(tree, text):
    """(scope, source) of every autouse fixture; scope "function" when not given.

    The source includes the module-level helpers the fixture calls (one level).
    """
    functions = {n.name: ast.get_source_segment(text, n) or "" for n in tree.body if isinstance(n, ast.FunctionDef)}
    out = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            for deco in node.decorator_list:
                seg = ast.get_source_segment(text, deco) or ""
                if "autouse=True" in seg:
                    scope = re.search(r"scope=[\"'](\w+)", seg)
                    called = {c.func.id for c in ast.walk(node) if isinstance(c, ast.Call) and isinstance(c.func, ast.Name)}
                    body = "\n".join([functions[node.name]] + [functions[n] for n in sorted(called) if n in functions])
                    out.append((scope.group(1) if scope else "function", body))
    return out


@pytest.mark.parametrize("scope", ["function", "module"])
def test_conftest_restores_the_campaign_module_after_every_test_and_module(scope):
    """Per test, and per module: module-scoped fixtures run campaign worker _init()."""
    text = (TESTS / "conftest.py").read_text(encoding="utf-8")
    bodies = [body for s, body in _autouse_fixture_bodies(ast.parse(text), text) if s == scope]
    assert any("campaign_state" in body and "restore" in body for body in bodies),         f"no autouse {scope}-scope fixture restores the campaign module (tests/campaign_state.py)"


def test_campaign_module_fixture_ignores_a_stand_in_in_sys_modules(monkeypatch):
    """The session's real campaign module, not whatever sys.modules holds when first asked."""
    import types

    from tests import conftest

    stand_in = types.ModuleType("od_gravity_covariance_campaign")
    monkeypatch.setitem(sys.modules, "od_gravity_covariance_campaign", stand_in)
    assert conftest._session_campaign_module() is not stand_in
