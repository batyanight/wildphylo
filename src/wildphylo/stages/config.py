"""config stage: validate pathogen configs, and the installation itself."""

from __future__ import annotations

import importlib.metadata
import logging
import shutil
import subprocess
from pathlib import Path
from typing import TYPE_CHECKING

import wildphylo
from wildphylo import config
from wildphylo.cli import step

if TYPE_CHECKING:
    import argparse

log = logging.getLogger("wildphylo.config")


def add_arguments_validate(parser: argparse.ArgumentParser) -> None:
    """``wildphylo config validate CONFIG [CONFIG ...] [--strict]``."""
    parser.add_argument("configs", nargs="+", help="pathogen config YAML files")
    parser.add_argument("--strict", action="store_true", help="treat warnings as failures")


@step(
    "config",
    "validate",
    "Validate pathogen configs; non-zero on errors (or warnings with --strict)",
)
def validate(args: argparse.Namespace) -> int:
    """Validate pathogen configs without running anything.

    Delegates to :func:`wildphylo.config.main` with the same arguments. Exit code is
    non-zero on errors, or on warnings too with ``--strict``.
    """
    argv = list(args.configs) + (["--strict"] if args.strict else [])
    return config.main(argv)


def add_arguments_doctor(parser: argparse.ArgumentParser) -> None:
    """``wildphylo config doctor``."""
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="print only failures",
    )


def checks() -> list[tuple[str, bool, str]]:
    """Each check as (name, ok, detail). Pure, so the test can read the list."""
    out: list[tuple[str, bool, str]] = []

    module_version = wildphylo.__version__
    try:
        dist_version = importlib.metadata.version("wildphylo")
    except importlib.metadata.PackageNotFoundError:
        dist_version = ""

    out.append(
        (
            "package is installed",
            bool(dist_version),
            dist_version or 'no distribution metadata; run `pip install -e ".[dev]"`',
        )
    )
    # The remedy depends on which metadata was read: a leftover egg-info in the
    # current directory shadows a sound install, and reinstalling keeps it (#51).
    source = importlib.metadata.distribution("wildphylo").locate_file("") if dist_version else ""
    # The failure this check exists for: pip reported 0.1.0 while the module
    # would not import at all, so pytest, the CLI and every Snakemake dry run
    # were broken in the same environment with three different error messages.
    out.append(
        (
            "installed version matches the imported module",
            bool(dist_version) and dist_version == module_version,
            f"metadata says {dist_version or '(none)'}, module says {module_version}"
            + (f" (metadata read from {Path(str(source)).resolve()})" if source else ""),
        )
    )

    module_file = Path(wildphylo.__file__ or "")
    out.append(
        (
            "module resolves to a real file",
            module_file.is_file(),
            str(module_file) or "wildphylo.__file__ is unset",
        )
    )

    try:
        snakefile = wildphylo.workflow_path()
        ships = snakefile.is_file()
        detail = str(snakefile)
    except Exception as exc:  # noqa: BLE001 -- any failure here is a broken install
        ships, detail = False, f"workflow_path() raised: {exc}"
    out.append(("the Snakefile ships inside the package", ships, detail))

    script = shutil.which("wildphylo")
    out.append(("the `wildphylo` command is on PATH", bool(script), script or "not found"))

    if script:
        proc = subprocess.run(  # fixed argv, shell=False
            [script, "--help"],
            capture_output=True,
            text=True,
            check=False,
        )
        out.append(
            (
                "the `wildphylo` command runs",
                proc.returncode == 0,
                f"exit {proc.returncode}"
                + (f": {proc.stderr.strip()[:200]}" if proc.stderr else ""),
            )
        )

    return out


@step(
    "config",
    "doctor",
    "Check this environment's wildphylo installation; non-zero if anything is wrong",
)
def doctor(args: argparse.Namespace) -> int:
    """Check that the installed package in this environment is usable.

    A stale editable install is invisible until something else fails: pip
    reports a version, the import fails, and `pytest`, `wildphylo --help` and
    every Snakemake dry run break with three unrelated-looking errors. This
    reports the one cause.

    Exit code is 1 when any check fails, so it can gate a run.
    """
    results = checks()
    failed = [r for r in results if not r[1]]

    for name, ok, detail in results:
        if ok and args.quiet:
            continue
        mark = "ok   " if ok else "FAIL "
        log.info("%s%-46s %s", mark, name, detail)

    if failed:
        log.error(
            '%d of %d checks failed. Usually fixed by: pip install -e ".[dev]"',
            len(failed),
            len(results),
        )
        return 1
    log.info("all %d checks passed", len(results))
    return 0
