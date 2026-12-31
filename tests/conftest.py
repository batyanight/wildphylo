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


# Twelve-taxon topologies shared by the segment tests (same strings as in
# tests/test_segments.py): identical, one tip moved, and fully relabelled.
_TOPOLOGIES = {
    "congruent": (
        "((((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):2,"
        "(((G:1,H:1):1,(I:1,J:1):1):1,(K:1,L:1):1):2);"
    ),
    "one_moved": (
        "((((A:1,B:1):1,(C:1,L:1):1):1,(E:1,F:1):1):2,"
        "(((G:1,H:1):1,(I:1,J:1):1):1,(K:1,D:1):1):2);"
    ),
    "swapped": (
        "((((A:1,G:1):1,(C:1,I:1):1):1,(E:1,K:1):1):2,"
        "(((B:1,H:1):1,(D:1,J:1):1):1,(F:1,L:1):1):2);"
    ),
}


@pytest.fixture(scope="session")
def topologies() -> dict[str, str]:
    """Newick strings: congruent, one_moved, swapped."""
    return dict(_TOPOLOGIES)


@pytest.fixture(scope="session")
def repo_root() -> Path:
    return ROOT


@pytest.fixture(scope="session")
def configs(repo_root) -> list[Path]:
    """Every shipped pathogen config except the template."""
    return sorted(
        p for p in (repo_root / "config" / "pathogen").glob("*.yaml") if not p.name.startswith("_")
    )
