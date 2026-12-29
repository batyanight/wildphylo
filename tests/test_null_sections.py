"""A null top-level section is a validation error, not a traceback (home#517, wildphylo#15)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from wildphylo import config as cfgmod

ROOT = Path(__file__).resolve().parents[1]

# Every top-level section validate() reads as a mapping.
SECTIONS = [
    "fetch",
    "dates",
    "hosts",
    "tree",
    "beast",
    "locus",
    "temporal_signal",
    "virus",
    "segments",
    "references",
]


def _cfg(name="cdv.yaml"):
    cfg = yaml.safe_load((ROOT / "tests/fixtures/configs" / name).read_text())
    cfg.setdefault("temporal_signal", {})
    cfg.setdefault("virus", {})
    cfg.setdefault("segments", {})
    cfg.setdefault("references", {})
    return cfg


@pytest.mark.parametrize("section", SECTIONS)
def test_null_section_is_an_error_naming_the_key(section):
    cfg = _cfg()
    cfg[section] = None
    errors, _ = cfgmod.validate(cfg)
    assert any(section in e and "null" in e for e in errors), errors


def test_null_loci_is_an_error_naming_the_key():
    cfg = _cfg()
    cfg["loci"] = None
    del cfg["locus"]
    errors, _ = cfgmod.validate(cfg)
    assert any("loci" in e and "null" in e for e in errors), errors


def test_absent_optional_sections_are_still_fine():
    cfg = _cfg()
    for key in ("temporal_signal", "virus", "segments", "references"):
        cfg.pop(key, None)
    errors, _ = cfgmod.validate(cfg)
    assert not [e for e in errors if "null" in e]


def test_cli_exits_nonzero_without_traceback(tmp_path, capsys):
    cfg = _cfg()
    cfg["temporal_signal"] = None
    path = tmp_path / "null-ts.yaml"
    path.write_text(yaml.safe_dump(cfg))
    rc = cfgmod.main([str(path)])
    out = capsys.readouterr()
    assert rc != 0
    assert "temporal_signal" in out.out + out.err
    assert "Traceback" not in out.out + out.err
