"""The suite refuses to start on an install ``wildphylo config doctor`` rejects.

A broken install used to surface as four assertion failures in
``test_config_doctor.py``, in every local report, where a real regression would
have to be spotted among them (#51). Each test here starts a second pytest in a
deliberately broken environment and reads what it prints.
"""

from __future__ import annotations

import os
import subprocess
import sys
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pathlib import Path

REMEDY = 'pip install -e ".[dev]"'


def collect(repo_root: Path, **env: str) -> subprocess.CompletedProcess[str]:
    """Start pytest on one small file, collecting only, with ``env`` changed."""
    return subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "tests/test_config_doctor.py"],
        cwd=repo_root,
        env={**os.environ, **env},
        capture_output=True,
        text=True,
        check=False,
    )


def assert_stopped_once(proc: subprocess.CompletedProcess[str]) -> str:
    """The run stopped before collecting, naming the remedy exactly once."""
    said = proc.stdout + proc.stderr
    assert proc.returncode != 0, said
    assert said.count(REMEDY) == 1, said
    assert "test_doctor_passes" not in said, "tests were still collected"
    return said


def test_stale_metadata_stops_the_run_and_says_where_it_is(repo_root, tmp_path):
    egg = tmp_path / "wildphylo.egg-info"
    egg.mkdir()
    (egg / "PKG-INFO").write_text("Metadata-Version: 2.1\nName: wildphylo\nVersion: 0.1.0\n")
    said = assert_stopped_once(collect(repo_root, PYTHONPATH=str(tmp_path)))
    assert "metadata says 0.1.0" in said
    assert str(tmp_path) in said


def test_env_not_activated_stops_the_run(repo_root):
    said = assert_stopped_once(collect(repo_root, PATH="/usr/bin:/bin"))
    assert "command is on PATH" in said
    assert "conda activate wildphylo" in said


def test_package_that_does_not_import_stops_the_run(repo_root, tmp_path):
    broken = tmp_path / "wildphylo"
    broken.mkdir()
    (broken / "__init__.py").write_text("raise ImportError('half-installed')\n")
    said = assert_stopped_once(collect(repo_root, PYTHONPATH=str(tmp_path)))
    assert "half-installed" in said
