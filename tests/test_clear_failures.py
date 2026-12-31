"""Failures that name their cause (wildphylo#15, "Validator robustness").

Four checks: a missing IQ-TREE binary, a null `hosts.wild_groups`, a missing
`locus.name`, and a config with no `beast.seeds` and no `beast.n_chains`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from wildphylo import config as cfgmod

ROOT = Path(__file__).resolve().parents[1]


def _cfg(name: str = "cdv.yaml") -> dict:
    return yaml.safe_load((ROOT / "tests/fixtures/configs" / name).read_text())


# --- 1. no IQ-TREE binary --------------------------------------------------


def test_find_iqtree_with_nothing_on_path_names_the_names_and_the_config_key(monkeypatch):
    from wildphylo.stages.tree import _find_iqtree

    monkeypatch.setenv("PATH", "")
    with pytest.raises(RuntimeError) as exc:
        _find_iqtree(None)
    msg = str(exc.value)
    for name in ("iqtree3", "iqtree2", "iqtree", "tree.binary"):
        assert name in msg, msg


def test_find_iqtree_returns_the_configured_binary_without_looking_at_path(monkeypatch):
    from wildphylo.stages.tree import _find_iqtree

    monkeypatch.setenv("PATH", "")
    assert _find_iqtree("/opt/iqtree/bin/iqtree-custom") == "/opt/iqtree/bin/iqtree-custom"


def test_find_iqtree_prefers_the_newest_name_on_path(monkeypatch, tmp_path):
    from wildphylo.stages.tree import _find_iqtree

    for name in ("iqtree2", "iqtree"):
        exe = tmp_path / name
        exe.write_text("#!/bin/sh\n")
        exe.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    assert _find_iqtree(None) == "iqtree2"


# --- 2. hosts.wild_groups: null --------------------------------------------


def test_null_wild_groups_is_an_error():
    cfg = _cfg()
    cfg["hosts"]["wild_groups"] = None
    errors, _ = cfgmod.validate(cfg)
    assert "hosts.wild_groups is null; give it a list or remove the key" in errors, errors


def test_empty_wild_groups_stays_a_warning():
    cfg = _cfg()
    cfg["hosts"]["wild_groups"] = []
    errors, warnings = cfgmod.validate(cfg)
    assert not any("wild_groups" in e for e in errors), errors
    assert any("hosts.wild_groups is empty" in w for w in warnings), warnings


# --- 3. locus.name ---------------------------------------------------------


@pytest.mark.parametrize("bad", ["missing", "", None, 7, ["N"]])
def test_single_locus_name_must_be_a_non_empty_string(bad):
    cfg = _cfg()
    if bad == "missing":
        del cfg["locus"]["name"]
    else:
        cfg["locus"]["name"] = bad
    errors, _ = cfgmod.validate(cfg)
    assert any("locus.name must be a non-empty string" in e for e in errors), errors


def test_single_locus_with_a_name_has_no_name_error():
    errors, _ = cfgmod.validate(_cfg())
    assert not any("locus.name" in e for e in errors), errors


@pytest.mark.parametrize("bad", ["missing", "", None, 7])
def test_loci_entry_name_must_be_a_non_empty_string(bad):
    cfg = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    if bad == "missing":
        del cfg["loci"][0]["name"]
    else:
        cfg["loci"][0]["name"] = bad
    errors, _ = cfgmod.validate(cfg)
    assert any("loci[0].name must be a non-empty string" in e for e in errors), errors


# --- regression pin: neither beast.seeds nor beast.n_chains ----------------


def test_config_with_neither_seeds_nor_n_chains_fails_validation():
    cfg = _cfg()
    cfg["beast"].pop("seeds", None)
    cfg["beast"].pop("n_chains", None)
    errors, _ = cfgmod.validate(cfg)
    assert any("beast.seeds has 0 entries but n_chains is" in e for e in errors), errors


def test_unset_coordinate_reference_accession_warning_says_what_happens():
    cfg = _cfg()
    cfg["locus"]["coordinate_reference"].pop("accession", None)
    _, warnings = cfgmod.validate(cfg)
    msg = next(w for w in warnings if "coordinate_reference.accession is unset" in w)
    assert "least-gapped" in msg, msg
    assert "alignment columns" not in msg, msg


# --- imprecise_date_policy: exclude (DR-022) --------------------------------


def test_exclude_date_policy_is_an_error_naming_the_working_values():
    cfg = _cfg()
    cfg["dates"]["imprecise_date_policy"] = "exclude"
    errors, _ = cfgmod.validate(cfg)
    msg = next(e for e in errors if "imprecise_date_policy" in e)
    assert "exclude" in msg
    assert "nothing implements it yet" in msg
    assert "midpoint" in msg
    assert "interval" in msg


def test_exclude_per_locus_date_policy_is_an_error_naming_the_working_values():
    cfg = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    cfg["loci"][0]["imprecise_date_policy"] = "exclude"
    errors, _ = cfgmod.validate(cfg)
    msg = next(e for e in errors if "loci[" in e and "imprecise_date_policy" in e)
    assert "nothing implements it yet" in msg
    assert "midpoint" in msg
    assert "interval" in msg


@pytest.mark.parametrize("policy", ["midpoint", "interval"])
def test_working_date_policies_still_validate(policy):
    cfg = _cfg()
    cfg["dates"]["imprecise_date_policy"] = policy
    errors, _ = cfgmod.validate(cfg)
    assert not any("imprecise_date_policy" in e for e in errors), errors


def test_an_unknown_date_policy_still_names_the_working_values():
    cfg = _cfg()
    cfg["dates"]["imprecise_date_policy"] = "median"
    errors, _ = cfgmod.validate(cfg)
    assert any("must be midpoint|interval" in e and "'median'" in e for e in errors), errors


# --- length defaults agree with the template (DR-023) -----------------------


def _annotated_record(n):
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    rec = SeqRecord(Seq("A" * n), id="XX000001.1", description="a gene")
    rec.features.append(SeqFeature(FeatureLocation(0, n), type="CDS", qualifiers={"gene": ["H"]}))
    return rec


def test_annotated_feature_of_250_nt_is_too_short_with_the_default_minimum():
    from wildphylo.stages.curate import extract_locus

    locus = {"aliases": ["H"], "expected_length": 1824}  # no min_usable_length
    _, how = extract_locus(_annotated_record(250), locus, {})
    assert how.endswith("_too_short"), how


def test_annotated_feature_of_300_nt_is_not_too_short_with_the_default_minimum():
    from wildphylo.stages.curate import extract_locus

    locus = {"aliases": ["H"], "expected_length": 1824}
    _, how = extract_locus(_annotated_record(300), locus, {})
    assert not how.endswith("_too_short"), how


def test_code_defaults_equal_the_templates_values():
    """The template and the code state the same number (DR-023)."""
    from wildphylo.stages.curate import _DEFAULT_MIN_USABLE_LENGTH
    from wildphylo.stages.fetch import _DEFAULT_MIN_LENGTH

    tpl = yaml.safe_load((ROOT / "config/pathogen/_template.yaml").read_text())
    assert tpl["fetch"]["min_length"] == _DEFAULT_MIN_LENGTH
    assert tpl["locus"]["min_usable_length"] == _DEFAULT_MIN_USABLE_LENGTH


def test_fetch_query_uses_300_when_min_length_is_left_out():
    from wildphylo.stages.fetch import build_query

    cfg = {"fetch": {"taxid": 11232}}
    assert "300:" in build_query(cfg), build_query(cfg)


# --- keys nothing reads, removed under DR-016 (2026-12-30) -------------------


def test_removed_keys_are_ignored_without_a_message():
    """A config that still sets them validates as it does without them."""
    base = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    with_keys = yaml.safe_load((ROOT / "config/pathogen/btv.yaml").read_text())
    with_keys["hosts"]["reservoir_candidates"] = ["no_such_group"]
    with_keys["references"]["assign_from"] = "no_such_locus"
    with_keys["tree"]["threads"] = "AUTO"
    with_keys["virus"]["reassortment_expected"] = True
    assert cfgmod.validate(with_keys) == cfgmod.validate(base)


def test_the_shipped_configs_no_longer_set_virus_reassortment_expected():
    for path in (ROOT / "config/pathogen").glob("*.yaml"):
        cfg = yaml.safe_load(path.read_text())
        assert "reassortment_expected" not in (cfg.get("virus") or {}), path.name
