"""Tests for ``wildphylo config doctor``.

The failure this step exists for: pip reported wildphylo 0.1.0 in the conda
env while the module would not import at all, so ``pytest``, ``wildphylo
--help`` and every Snakemake dry run were broken at once, each with an error
that looked like a different problem. Nothing reported the common cause.
"""

from __future__ import annotations

import contextlib
import io
import logging

import pytest

from wildphylo import cli
from wildphylo.stages import config as config_stage


def run_cli(*argv):
    """Run ``wildphylo <argv>`` in-process; return the exit code."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            return cli.main([str(a) for a in argv])
        except SystemExit as exc:
            return exc.code if isinstance(exc.code, int) else 1


def test_doctor_passes_on_a_sound_install():
    assert run_cli("config", "doctor") == 0


def test_every_check_passes_in_this_environment():
    failed = [name for name, ok, _ in config_stage.checks() if not ok]
    assert not failed, f"checks failing in the test environment: {failed}"


def test_doctor_fails_when_the_metadata_version_disagrees(monkeypatch, caplog):
    """
    The real failure, reproduced. A stale editable install leaves pip
    reporting one version while the imported module is another, or absent.
    A check that cannot fire would not have caught it.
    """
    monkeypatch.setattr(
        config_stage.importlib.metadata,
        "version",
        lambda _name: "0.1.0",
    )
    caplog.set_level(logging.INFO, logger="wildphylo.config")
    assert run_cli("config", "doctor") == 1
    assert "0.1.0" in caplog.text
    assert "pip install -e" in caplog.text


def test_doctor_fails_when_the_package_is_not_installed(monkeypatch, caplog):
    def raise_missing(_name):
        raise config_stage.importlib.metadata.PackageNotFoundError(_name)

    monkeypatch.setattr(config_stage.importlib.metadata, "version", raise_missing)
    caplog.set_level(logging.INFO, logger="wildphylo.config")
    assert run_cli("config", "doctor") == 1
    assert caplog.text.count("pip install -e") == 1, "the remedy is named once"


def test_doctor_fails_when_the_console_script_is_missing(monkeypatch):
    monkeypatch.setattr(config_stage.shutil, "which", lambda _name: None)
    assert run_cli("config", "doctor") == 1


def test_doctor_fails_when_the_snakefile_does_not_ship(monkeypatch):
    """`pip install wildphylo@git+...@tag` once gave a working CLI and no
    pipeline, because the Snakefile sat outside the package."""

    def raise_missing():
        msg = "the install is broken or predates 0.3.0"
        raise FileNotFoundError(msg)

    monkeypatch.setattr(config_stage.wildphylo, "workflow_path", raise_missing)
    assert run_cli("config", "doctor") == 1


@pytest.mark.parametrize("quiet", [True, False])
def test_quiet_hides_passing_checks_only(caplog, quiet):
    caplog.set_level(logging.INFO, logger="wildphylo.config")
    argv = ["config", "doctor"] + (["--quiet"] if quiet else [])
    assert run_cli(*argv) == 0
    assert ("package is installed" in caplog.text) is not quiet
