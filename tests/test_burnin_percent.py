"""The MCC burn-in percentage equals beast.burnin_fraction (home#516, wildphylo#15)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from wildphylo import config as cfgmod

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("fraction", "percent"),
    [(0.29, 29), (0.57, 57), (0.1, 10), (0.0, 0), (0.07, 7), (0.5, 50)],
)
def test_burnin_percent_is_exact(fraction, percent):
    assert cfgmod.burnin_percent(fraction) == percent


@pytest.mark.parametrize("fraction", [0.125, 0.295, -0.1, 1.0, 1.5, "ten", None, True])
def test_burnin_percent_refuses_what_logcombiner_cannot_take(fraction):
    with pytest.raises((TypeError, ValueError), match="burnin_fraction"):
        cfgmod.burnin_percent(fraction)


def _cfg():
    return yaml.safe_load((ROOT / "tests/fixtures/configs/cdv.yaml").read_text())


def test_validate_refuses_fraction_that_is_not_a_whole_percent():
    cfg = _cfg()
    cfg["beast"]["burnin_fraction"] = 0.125
    errors, _ = cfgmod.validate(cfg)
    assert any("beast.burnin_fraction" in e and "whole percent" in e for e in errors)


def test_validate_accepts_whole_percent_and_absent_key():
    cfg = _cfg()
    cfg["beast"]["burnin_fraction"] = 0.29
    assert not [e for e in cfgmod.validate(cfg)[0] if "burnin" in e]
    del cfg["beast"]["burnin_fraction"]
    assert not [e for e in cfgmod.validate(cfg)[0] if "burnin" in e]
