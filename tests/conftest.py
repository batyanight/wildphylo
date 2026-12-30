"""Shared test fixtures and path setup."""

from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def install_faults() -> list[str]:
    """What ``wildphylo config doctor`` finds wrong with this env's install."""
    try:
        from wildphylo.stages.config import checks
    except Exception as exc:  # noqa: BLE001 -- any failure to import is a broken install
        return [f"wildphylo does not import: {exc}"]
    return [f"{name}: {detail}" for name, ok, detail in checks() if not ok]


def pytest_sessionstart() -> None:
    """Stop before collecting when the install is broken (#51).

    That is one environment fault, not a failure in each test that touches it.
    """
    faults = install_faults()
    if faults:
        raise pytest.UsageError(
            "this env's wildphylo install is broken ("
            + "; ".join(faults)
            + '). Fix: conda activate wildphylo, then pip install -e ".[dev]"'
        )


@pytest.fixture(scope="session")
def repo_root() -> Path:
    return ROOT


@pytest.fixture(scope="session")
def configs(repo_root) -> list[Path]:
    """Every shipped pathogen config except the template."""
    return sorted(
        p for p in (repo_root / "config" / "pathogen").glob("*.yaml") if not p.name.startswith("_")
    )
