"""Run one verification tier of the Lunar OD test suite (WP7.2, REQ-SW-002).

    python tools/run_tier.py commit            # every push: L0 + L1 + L7, kernel-free
    python tools/run_tier.py desktop           # desktop change: offscreen Qt tests, kernel-free
    python tools/run_tier.py pr                # every PR: L2 + kernel-backed L0/L1/L7
    python tools/run_tier.py reference         # reference platform: SIMD-sensitive gate replays
    python tools/run_tier.py nightly           # L3 + L4 + full regression incl. slow
    python tools/run_tier.py release           # L5 real data
    python tools/run_tier.py random -- --randomly-seed=20261206   # REQ-SW-004 random order
    python tools/run_tier.py --list            # print every tier's selection

Levels and resource markers come from tests/levels.py (applied by tests/conftest.py).
Every tier runs with --strict-levels, so an unclassified test file stops the run with
the table row that fixes it. Kernel-backed tiers pass --require-kernels: a missing
kernel FAILS every `spice` test instead of skipping it (REQ-SW-003). Kernels come from
LUNAR_OD_KERNEL_DIR (CI: tools/fetch_kernels.py); see docs/assurance/test-levels.md.
The tier name is passed to pytest in LUNAR_OD_TEST_TIER; tests/conftest.py writes it
into the session's test-run record, which the desktop Arşiv shows per tier.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

#: tier -> (pytest -m expression, kernels required, slow tests enabled, purpose)
TIERS: dict[str, tuple[str, bool, bool, str]] = {
    "commit": (
        "(analytic or derivative or contract_negative) and not spice and not campaign and not qt and not slow"
        " and not reference_platform and not gravity and not benchmark",
        False, False,
        "every push: L0 + L1 + L7 that need no kernels, campaign data or desktop"),
    "desktop": (
        "qt and not slow and not spice and not campaign",
        False, False,
        "desktop change: the offscreen PyQt5 tests that need no kernels or campaign data"),
    "pr": (
        "(external_oracle or ((analytic or derivative or contract_negative) and spice)) "
        "and not campaign and not qt and not slow and not reference_platform and not benchmark",
        True, False,
        "every pull request: L2 plus the kernel-dependent L0/L1/L7, on verified kernels"),
    "reference": (
        "reference_platform",
        True, False,
        "on the reference platform only: SIMD-sensitive gate replays and bit-exact records (fail off-platform)"),
    "nightly": (
        "",
        True, True,
        "nightly: L3 + L4 and the full regression (every level, slow tests on)"),
    "random": (
        "not benchmark",
        True, False,
        "random order (WP7.3, REQ-SW-004): the full regression shuffled by pytest-randomly; pass --randomly-seed=N"),
    "release": (
        "real_data",
        True, True,
        "release: L5 real-data tests"),
}


def command_for(tier: str, extra: list[str] | None = None, junitxml: str | None = None) -> list[str]:
    expression, kernels, _slow, _purpose = TIERS[tier]
    command = [sys.executable, "-m", "pytest", "--strict-levels", "-ra"]
    if expression:
        command += ["-m", expression]
    if kernels:
        command.append("--require-kernels")
    if tier == "reference":
        command.append("--reference-platform")
    if tier == "random":
        command += ["-p", "randomly"]
    if junitxml:
        command.append("--junitxml=" + junitxml)
    return command + list(extra or [])


def child_environment(tier: str, base: Mapping[str, str]) -> dict[str, str]:
    """The environment of the pytest child process for ``tier``; ``base`` is not changed.

    PYTHONPATH is set to exactly this checkout's ``src``. An inherited PYTHONPATH can point
    at another checkout, and with no PYTHONPATH at all ``import lunar_od`` resolves to the
    checkout that is pip-installed (editable) in the interpreter's environment. In a linked
    worktree that shares a virtual environment, that is a different checkout, so the tier
    would test the wrong source.
    """
    env = dict(base)
    env["PYTHONPATH"] = str(ROOT / "src")
    env.setdefault("MPLBACKEND", "Agg")
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    if TIERS[tier][2]:
        env["LUNAR_OD_RUN_SLOW_TESTS"] = "1"
    return env


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tier", nargs="?", choices=sorted(TIERS))
    parser.add_argument("--list", action="store_true", help="print every tier's selection and exit")
    parser.add_argument("--junitxml", help="save a JUnit report")
    parser.add_argument("pytest_args", nargs=argparse.REMAINDER, help="extra pytest arguments after --")
    args = parser.parse_args(argv)
    if args.list or not args.tier:
        for name, (expression, kernels, slow, purpose) in TIERS.items():
            print(f"{name:8s} {purpose}\n         -m {expression or '(all tests)'!r}"
                  f"  kernels={'required' if kernels else 'none'}  slow={'on' if slow else 'off'}")
        return 0 if args.list else 2
    extra = [a for a in args.pytest_args if a != "--"]
    env = child_environment(args.tier, os.environ)
    env["LUNAR_OD_TEST_TIER"] = args.tier
    if args.junitxml:
        Path(args.junitxml).resolve().parent.mkdir(parents=True, exist_ok=True)
    command = command_for(args.tier, extra, args.junitxml)
    print(f"Tier {args.tier}: {TIERS[args.tier][3]}", flush=True)
    print(" ".join(command), flush=True)
    return subprocess.call(command, cwd=ROOT, env=env)


if __name__ == "__main__":
    raise SystemExit(main())
