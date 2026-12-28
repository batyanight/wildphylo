"""Dead config keys (#14): an unknown top-level key warns; removed keys stay out of configs."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from wildphylo import config as cfgmod

ROOT = Path(__file__).resolve().parents[1]
REMOVED = ("substitution_model", "on_weak", "max_concentration", "strata")


def _shipped():
    return sorted((ROOT / "config" / "pathogen").glob("*.yaml"))


def test_unknown_top_level_key_is_warned():
    cfg = yaml.safe_load((ROOT / "tests/fixtures/configs/cdv.yaml").read_text())
    cfg["bogus_setting"] = 1
    _, warnings = cfgmod.validate(cfg)
    assert any("unknown top-level key 'bogus_setting'" in w for w in warnings)


def test_shipped_and_fixture_configs_have_no_unknown_top_level_keys():
    for path in [*_shipped(), *(ROOT / "tests/fixtures/configs").glob("*.yaml")]:
        cfg = yaml.safe_load(path.read_text())
        extra = [k for k in cfg if k not in cfgmod.KNOWN_TOP_LEVEL and not k.startswith("_")]
        assert not extra, f"{path.name}: {extra}"


def test_removed_keys_are_gone_from_shipped_configs():
    for path in _shipped():
        text = path.read_text()
        for key in REMOVED:
            assert f"{key}:" not in text, f"{path.name} still sets {key}"


@pytest.mark.parametrize("bad", ["Strict", "relaxed_exponential"])
def test_validate_rejects_unknown_clock_model(bad, tmp_path):
    cfg = yaml.safe_load((ROOT / "tests/fixtures/configs/cdv.yaml").read_text())
    cfg["beast"]["clock_model"] = bad
    errors, _ = cfgmod.validate(cfg)
    assert any("beast.clock_model" in e and repr(bad) in e for e in errors), errors
    path = tmp_path / "bad.yaml"
    path.write_text(yaml.safe_dump(cfg))
    assert cfgmod.main([str(path)]) == 1


def test_validate_accepts_both_real_clock_models():
    for model in ("strict", "relaxed_lognormal"):
        cfg = yaml.safe_load((ROOT / "tests/fixtures/configs/cdv.yaml").read_text())
        cfg["beast"]["clock_model"] = model
        errors, _ = cfgmod.validate(cfg)
        assert not any("clock_model" in e for e in errors), errors
