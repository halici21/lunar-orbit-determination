"""tools/run_public_checks.py: the pytest child tests THIS checkout, with external data isolated.

The runner used to remove PYTHONPATH. With no PYTHONPATH, ``import lunar_od`` resolves to the
checkout pip-installed (editable) in the virtual environment, so a run from a linked worktree
that shares a venv tested another checkout's source. CI installs the same checkout, so there
the fix selects the same code.
"""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import run_public_checks  # noqa: E402

_DATA_KEYS = ("LUNAR_OD_PROJECT_ROOT", "LUNAR_OD_CAMPAIGN_ROOT", "LUNAR_OD_GRAVITY_ROOT", "LUNAR_OD_KERNEL_DIR")


def test_child_environment_puts_only_this_checkouts_src_on_pythonpath(tmp_path):
    """An inherited PYTHONPATH (another checkout) is replaced; the caller's mapping is not changed."""
    base = {"PYTHONPATH": os.pathsep.join(["C:/elsewhere/python_port/src", "C:/other"]),
            "LUNAR_OD_KERNEL_DIR": "C:/real/kernels"}
    env = run_public_checks.child_environment(base, tmp_path)
    assert env["PYTHONPATH"] == str(ROOT / "src")
    assert base == {"PYTHONPATH": os.pathsep.join(["C:/elsewhere/python_port/src", "C:/other"]),
                    "LUNAR_OD_KERNEL_DIR": "C:/real/kernels"}
    assert env["QT_QPA_PLATFORM"] == "offscreen"


def test_child_environment_points_every_data_override_at_an_empty_folder(tmp_path):
    env = run_public_checks.child_environment({"LUNAR_OD_KERNEL_DIR": "C:/real/kernels"}, tmp_path)
    for key in _DATA_KEYS:
        folder = Path(env[key])
        assert folder.parent == tmp_path and folder.is_dir() and not any(folder.iterdir()), key


def test_child_process_imports_lunar_od_from_this_checkout(tmp_path):
    """The child runs outside the repository, so its working directory cannot supply ``lunar_od``."""
    data = tmp_path / "data"
    data.mkdir()
    env = run_public_checks.child_environment(os.environ, data)
    result = subprocess.run([sys.executable, "-c", "import lunar_od; print(lunar_od.__file__)"],
                            cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120, check=True)
    imported = Path(result.stdout.strip()).resolve()
    assert imported.is_relative_to((ROOT / "src" / "lunar_od").resolve()), imported
