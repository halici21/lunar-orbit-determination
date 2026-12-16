"""WP7.1 reference platform for SIMD-sensitive gate replays (docs/assurance/test-levels.md).

A few predeclared gates sit within floating-point / integration-floor distance of their
thresholds, and a few records are bit-exact; their value depends on the CPU instruction set
the numerics run on and, on Windows, on the C runtime's libm (numpy's float64 arcsin is the
CRT asin there).  Measured: studies/phase17/results/wp7_1_platform_gate_values/.  Their
recorded verdicts were produced where numpy dispatches AVX-512, Numba compiles for an
AVX-512 host, and the Windows C runtime is ucrtbase build 26100.  Tests marked
``reference_platform`` (rows in tests/levels.py) replay those verdicts and are meaningful
only there; elsewhere they skip, and under ``--reference-platform``
(tools/run_tier.py reference) they FAIL instead, so the gate is never silently unchecked.
"""
from __future__ import annotations

import os

MARKER = "reference_platform"

#: numpy SIMD features the recorded verdicts used (numpy._core._multiarray_umath.__cpu_features__).
NUMPY_FEATURES: tuple[str, ...] = ("AVX512F", "AVX512_SKX")
#: Environment variables that change the Numba code-generation target away from the host.
NUMBA_TARGET_OVERRIDES: tuple[str, ...] = ("NUMBA_CPU_NAME", "NUMBA_CPU_FEATURES", "NUMBA_DISABLE_JIT")
#: Environment variable that makes OpenBLAS use another CPU's kernels than the host's.
OPENBLAS_TARGET_OVERRIDE = "OPENBLAS_CORETYPE"
#: Windows C runtime build of the recording machine (ucrtbase.dll 10.0.26100.x). Windows Server 2022's
#: 10.0.20348 returns a different last bit of asin for identical input (WP2.7 G3, diagnostic run 46929308602).
UCRT_BUILD = 26100


def ucrt_build() -> int | None:
    """Build number of System32/ucrtbase.dll (third version field), or None off Windows."""
    import sys

    if sys.platform != "win32":
        return None
    import ctypes
    from ctypes import wintypes

    path = os.path.join(os.environ.get("WINDIR", r"C:\Windows"), "System32", "ucrtbase.dll")
    version = ctypes.WinDLL("version")
    size = version.GetFileVersionInfoSizeW(path, None)
    if not size:
        return None
    data = ctypes.create_string_buffer(size)
    if not version.GetFileVersionInfoW(path, 0, size, data):
        return None
    pointer, length = ctypes.c_void_p(), wintypes.UINT()
    if not version.VerQueryValueW(data, "\\", ctypes.byref(pointer), ctypes.byref(length)):
        return None
    fixed = ctypes.cast(pointer, ctypes.POINTER(wintypes.DWORD * 13)).contents
    return fixed[3] >> 16  # dwFileVersionLS high word: the build


def reference_platform_problem() -> str | None:
    """None on the reference platform; otherwise why this machine is not it."""
    problems = []
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as features
    except ImportError:  # pragma: no cover - numpy < 2
        from numpy.core._multiarray_umath import __cpu_features__ as features
    missing = [name for name in NUMPY_FEATURES if not features.get(name)]
    if missing:
        problems.append("numpy does not dispatch " + ", ".join(missing))
    overrides = [name for name in NUMBA_TARGET_OVERRIDES if os.environ.get(name)]
    if overrides:
        problems.append("Numba target overridden by " + ", ".join(overrides))
    if os.environ.get(OPENBLAS_TARGET_OVERRIDE):
        problems.append(f"OpenBLAS kernel overridden by {OPENBLAS_TARGET_OVERRIDE}")
    try:
        import llvmlite.binding as llvm

        host_features = llvm.get_host_cpu_features()
        if not host_features.get("avx512f", False):
            problems.append(f"Numba host CPU {llvm.get_host_cpu_name()!r} has no avx512f")
    except Exception as exc:  # llvmlite missing or API moved: fail closed
        problems.append(f"Numba host target unknown ({exc!r})")
    build = ucrt_build()
    if build != UCRT_BUILD:
        problems.append(f"C runtime ucrtbase build {build} is not {UCRT_BUILD}")
    return "; ".join(problems) or None
