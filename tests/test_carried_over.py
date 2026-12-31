"""Items carried over from wildphylo#15 (home#586): a removed key is ignored without a message."""

from __future__ import annotations

from pathlib import Path

import yaml

from wildphylo import config as cfgmod

ROOT = Path(__file__).resolve().parents[1]


def test_virus_reassortment_expected_is_ignored_without_a_message():
    """It is a nested key, so DR-016's top-level warning does not fire."""
    base = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    with_key = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    with_key["virus"]["reassortment_expected"] = True
    assert cfgmod.validate(with_key) == cfgmod.validate(base)


def test_the_shipped_configs_no_longer_set_it():
    for path in (ROOT / "config/pathogen").glob("*.yaml"):
        cfg = yaml.safe_load(path.read_text())
        assert "reassortment_expected" not in (cfg.get("virus") or {}), path.name
