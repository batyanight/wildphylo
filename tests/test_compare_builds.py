"""
Tests for the build-to-build comparison gate.

The framing being tested is that a large change between builds is a CURATION
REGRESSION until shown otherwise. New data arriving monthly moves a TMRCA by
months; a dataset that shrinks has almost always lost records to a changed
query. A gate that treated these as findings would publish the pipeline's own
bugs as results.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml

from wildphylo import cli
from wildphylo import config as cfgmod
from wildphylo.layout import BuildLayout
from wildphylo.stages import gates

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def mod():
    return gates


def real_temporal(verdict, r_squared, slope):
    """The shape `gates temporal` writes: values nested under regressions[0]."""
    return {
        "verdict": verdict,
        "regressions": [{"rooting": "given", "n": 100, "r_squared": r_squared, "slope": slope}],
    }


def make_build(root, date, accs=None, temporal=None, tmrca=None, gates=None):
    b = root / date
    if accs is not None:
        (b / "raw").mkdir(parents=True, exist_ok=True)
        (b / "raw" / "x.acc").write_text("\n".join(accs) + "\n")
    if temporal is not None:
        (b / "temporal").mkdir(parents=True, exist_ok=True)
        (b / "temporal" / "H_temporal_signal.json").write_text(json.dumps(temporal))
    if tmrca is not None:
        (b / "auspice").mkdir(parents=True, exist_ok=True)
        (b / "auspice" / "x.json").write_text(
            json.dumps({"tree": {"name": "ROOT", "node_attrs": {"num_date": {"value": tmrca}}}})
        )
    for rel, doc in (gates or {}).items():
        p = b / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(doc))
    b.mkdir(parents=True, exist_ok=True)
    return b


def auspice(tmrca):
    return {"tree": {"name": "ROOT", "node_attrs": {"num_date": {"value": tmrca}}}}


# --- the quiet-success case -------------------------------------------------


def test_a_normal_monthly_rebuild_is_clean(mod, tmp_path):
    prev = make_build(
        tmp_path,
        "20260901",
        accs=[f"A{i}" for i in range(100)],
        temporal=real_temporal("pass", 0.42, 7.1e-4),
    )
    curr = make_build(
        tmp_path,
        "20261001",
        accs=[f"A{i}" for i in range(108)],
        temporal=real_temporal("pass", 0.43, 7.2e-4),
    )
    c = mod.compare_builds(
        prev, curr, "x", current_auspice=auspice(1965.0), previous_auspice=auspice(1964.6)
    )
    assert c.verdict == "ok"


# --- the regressions --------------------------------------------------------


def test_losing_sequences_is_an_error_and_names_them(mod, tmp_path):
    prev = make_build(tmp_path, "20260901", accs=[f"A{i}" for i in range(100)])
    curr = make_build(tmp_path, "20261001", accs=[f"A{i}" for i in range(80)])
    c = mod.compare_builds(prev, curr, "x")
    assert c.verdict == "regression"
    msg = " ".join(f.message for f in c.findings if f.level == "error")
    assert "A80" in msg, "the lost accessions must be named, not just counted"


def test_sequence_loss_can_be_downgraded(mod, tmp_path):
    prev = make_build(tmp_path, "20260901", accs=["A", "B", "C"])
    curr = make_build(tmp_path, "20261001", accs=["A", "B"])
    c = mod.compare_builds(prev, curr, "x", alert_on_loss=False)
    assert c.verdict == "review"


def test_a_stable_count_hiding_a_composition_change_is_caught(mod, tmp_path):
    """
    The failure a count-only check cannot see: twenty records swapped out for
    twenty others. That is what a broken query produces.
    """
    prev = make_build(tmp_path, "20260901", accs=[f"A{i}" for i in range(100)])
    curr = make_build(
        tmp_path, "20261001", accs=[f"A{i}" for i in range(80)] + [f"B{i}" for i in range(20)]
    )
    c = mod.compare_builds(prev, curr, "x", alert_on_loss=False)
    msgs = " ".join(f.message for f in c.findings)
    assert "swapped out" in msgs
    assert "count is unchanged" in msgs


def test_a_big_tmrca_shift_is_an_error(mod, tmp_path):
    prev = make_build(tmp_path, "20260901", accs=["A"])
    curr = make_build(tmp_path, "20261001", accs=["A"])
    c = mod.compare_builds(
        prev,
        curr,
        "x",
        max_tmrca_shift=5.0,
        previous_auspice=auspice(1965.0),
        current_auspice=auspice(1925.0),
    )
    assert c.verdict == "regression"
    assert any("TMRCA" in f.message and f.level == "error" for f in c.findings)


def test_a_small_tmrca_shift_is_only_a_note(mod, tmp_path):
    prev = make_build(tmp_path, "20260901", accs=["A"])
    curr = make_build(tmp_path, "20261001", accs=["A"])
    c = mod.compare_builds(
        prev,
        curr,
        "x",
        max_tmrca_shift=5.0,
        previous_auspice=auspice(1965.0),
        current_auspice=auspice(1963.2),
    )
    assert c.verdict == "ok"


def test_a_gate_verdict_dropping_is_a_regression(mod, tmp_path):
    prev = make_build(
        tmp_path,
        "20260901",
        accs=["A"],
        temporal=real_temporal("pass", 0.4, 1e-4),
    )
    curr = make_build(
        tmp_path,
        "20261001",
        accs=["A"],
        temporal=real_temporal("fail", 0.4, 1e-4),
    )
    c = mod.compare_builds(prev, curr, "x")
    assert c.verdict == "regression"
    assert any("regressed" in f.message for f in c.findings)


def test_a_gate_verdict_improving_is_not_a_regression(mod, tmp_path):
    prev = make_build(
        tmp_path,
        "20260901",
        accs=["A"],
        temporal=real_temporal("weak", 0.4, 1e-4),
    )
    curr = make_build(
        tmp_path,
        "20261001",
        accs=["A"],
        temporal=real_temporal("pass", 0.4, 1e-4),
    )
    c = mod.compare_builds(prev, curr, "x")
    assert c.verdict == "ok"
    assert any("improved" in f.message for f in c.findings)


def test_per_clade_gates_are_compared_separately(mod, tmp_path):
    """
    One clade's trait-signal failing must not be hidden by another's passing.
    """
    g_prev = {
        "clades/america2/trait_signal.json": {"verdict": "pass"},
        "clades/asia1/trait_signal.json": {"verdict": "pass"},
    }
    g_curr = {
        "clades/america2/trait_signal.json": {"verdict": "fail"},
        "clades/asia1/trait_signal.json": {"verdict": "pass"},
    }
    prev = make_build(tmp_path, "20260901", accs=["A"], gates=g_prev)
    curr = make_build(tmp_path, "20261001", accs=["A"], gates=g_curr)
    c = mod.compare_builds(prev, curr, "x")
    assert c.verdict == "regression"
    assert any("america2" in f.message for f in c.findings)


def test_relative_change_keeps_its_sign(mod, tmp_path):
    """
    Regression. R^2 falling and R^2 rising are not the same event, and a
    magnitude printed with a leading + reads as the opposite of what happened.
    """
    prev = make_build(
        tmp_path,
        "20260901",
        accs=["A"],
        temporal=real_temporal("pass", 0.42, 1e-4),
    )
    curr = make_build(
        tmp_path,
        "20261001",
        accs=["A"],
        temporal=real_temporal("pass", 0.11, 1e-4),
    )
    c = mod.compare_builds(prev, curr, "x")
    r2 = next(f.message for f in c.findings if "R^2" in f.message)
    assert "-74%" in r2


def test_temporal_drop_is_read_from_regressions_zero(mod, tmp_path):
    """
    wildphylo#12 (first fault). The real report nests R^2 and slope under
    regressions[0]; reading the top level made the comparison silent.
    """
    prev = make_build(tmp_path, "20260901", accs=["A"], temporal=real_temporal("pass", 0.42, 1e-4))
    curr = make_build(tmp_path, "20261001", accs=["A"], temporal=real_temporal("pass", 0.11, 1e-4))
    c = mod.compare_builds(prev, curr, "x")
    assert any(f.level == "warn" and f.area == "temporal" for f in c.findings), c.findings


# --- the cases that must NOT be errors ---------------------------------------


def test_a_first_build_is_not_a_failure(tmp_path):
    """A new pathogen has nothing to compare against. That must not block it."""
    make_build(tmp_path / "p", "20261001", accs=["A"])
    out = tmp_path / "r.md"
    rc = cli.main(["gates", "compare", "--builds-dir", str(tmp_path / "p"), "--out", str(out)])
    assert rc == 0
    assert "nothing to compare" in out.read_text()


def test_a_first_build_writes_a_json_report_that_publish_can_read(tmp_path):
    """`publish dataset` needs build_comparison.json; a first build must still write one (#12)."""
    make_build(tmp_path / "p", "20261001", accs=["A"])
    out_json = tmp_path / "r.json"
    rc = cli.main(
        ["gates", "compare", "--builds-dir", str(tmp_path / "p"), "--out-json", str(out_json)]
    )
    assert rc == 0
    doc = json.loads(out_json.read_text())
    assert doc["verdict"] == "ok"
    assert doc["first_build"] is True
    assert doc["current"] == "20261001"


def test_a_missing_builds_directory_is_not_a_failure(tmp_path):
    rc = cli.main(["gates", "compare", "--builds-dir", str(tmp_path / "nope")])
    assert rc == 0


def test_a_tree_with_no_date_is_not_compared_as_zero(mod):
    """
    A tree that was not time-scaled has no TMRCA. Reading that as 0.0 would
    produce a two-thousand-year shift out of nothing.
    """
    assert mod.auspice_tmrca({"tree": {"name": "ROOT", "node_attrs": {}}}) is None
    assert mod.auspice_tmrca({}) is None
    assert mod.auspice_tmrca(None) is None


def test_auspice_tree_as_a_list_is_handled(mod):
    """Some Augur versions wrap the root in a single-element list."""
    doc = {"tree": [{"name": "ROOT", "node_attrs": {"num_date": {"value": 1965.0}}}]}
    assert mod.auspice_tmrca(doc) == pytest.approx(1965.0)


# --- both call signatures ---------------------------------------------------


def test_the_ci_invocation_works_without_an_auspice_json(tmp_path):
    """
    CI stops at the temporal gate, so there is no Auspice build to pass. The
    script must still compare what exists.
    """
    root = tmp_path / "cdv"
    make_build(
        root,
        "20260901",
        accs=["A", "B", "C"],
        temporal=real_temporal("pass", 0.4, 1e-4),
    )
    make_build(
        root,
        "20261001",
        accs=["A", "B"],
        temporal=real_temporal("pass", 0.4, 1e-4),
    )
    out = tmp_path / "r.md"
    rc = cli.main(
        ["gates", "compare", "--pathogen", "cdv", "--builds-dir", str(root), "--out", str(out)]
    )
    assert rc == 1, "a lost sequence should fail the step"
    assert "cdv" in out.read_text()


def test_the_snakemake_invocation_works_with_one(tmp_path):
    root = tmp_path / "cdv"
    make_build(root, "20260901", accs=["A"], tmrca=1965.0)
    make_build(root, "20261001", accs=["A"])
    cur = tmp_path / "current.json"
    cur.write_text(json.dumps(auspice(1964.8)))
    out = tmp_path / "r.md"
    rc = cli.main(
        [
            "gates",
            "compare",
            "--current",
            str(cur),
            "--builds-dir",
            str(root),
            "--max-tmrca-shift",
            "5.0",
            "--out",
            str(out),
        ]
    )
    assert rc == 0
    assert "TMRCA" in out.read_text()


def test_cli_help_works(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["gates", "compare", "--help"])
    rc = exc.value.code
    assert rc == 0
    assert "usage:" in capsys.readouterr().out.lower()


# --- --build-dir ------------------------------------------------------------

CDV_CONFIG = ROOT / "tests" / "fixtures" / "configs" / "cdv.yaml"


def _two_builds(tmp_path):
    """Two dated builds of the cdv fixture config; the newer one has its Auspice dataset."""
    cfg = cfgmod.load(CDV_CONFIG)
    root = tmp_path / "builds" / cfg["id"]
    make_build(root, "20260901", accs=["A"], tmrca=1965.0)
    make_build(root, "20261001", accs=["A"])
    layout = BuildLayout.at(root / "20261001", cfg)
    layout.auspice_dataset(cfg["nextstrain"]["build_name"]).parent.mkdir(parents=True)
    layout.auspice_dataset(cfg["nextstrain"]["build_name"]).write_text(json.dumps(auspice(1964.8)))
    return layout


def test_build_dir_compares_against_the_sibling_builds_and_writes_into_the_build(tmp_path):
    layout = _two_builds(tmp_path)
    rc = cli.main(
        ["gates", "compare", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    )
    assert rc == 0
    assert "TMRCA" in layout.build_comparison().read_text(), "the build's own dataset was used"
    assert json.loads(layout.build_comparison_json().read_text())


def test_build_dir_without_an_auspice_dataset_still_compares(tmp_path):
    layout = _two_builds(tmp_path)
    for path in layout.root.joinpath("auspice").iterdir():
        path.unlink()
    rc = cli.main(
        ["gates", "compare", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    )
    assert rc == 0
    assert layout.build_comparison().is_file()


def test_an_explicit_flag_beats_the_build_dir_default(tmp_path):
    layout = _two_builds(tmp_path)
    elsewhere = tmp_path / "elsewhere.md"
    argv = ["gates", "compare", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    assert cli.main([*argv, "--out", str(elsewhere)]) == 0
    assert elsewhere.is_file()
    assert not layout.build_comparison().exists()
    assert layout.build_comparison_json().is_file()


def test_the_sequence_loss_policy_follows_the_config_unless_a_flag_overrides_it(tmp_path):
    cfg = yaml.safe_load(CDV_CONFIG.read_text())
    cfg["nextstrain"]["update"]["alert_on_sequence_loss"] = False
    config = tmp_path / "cdv.yaml"
    config.write_text(yaml.safe_dump(cfg))
    root = tmp_path / "builds" / cfg["id"]
    make_build(root, "20260901", accs=["A", "B", "C"])
    make_build(root, "20261001", accs=["A"])
    argv = ["gates", "compare", "--config", str(config), "--build-dir", str(root / "20261001")]
    assert cli.main(argv) == 0, "alert_on_sequence_loss: false in the config"
    assert cli.main([*argv, "--alert-on-sequence-loss"]) == 1


def test_each_locus_keeps_its_own_temporal_verdict(mod, tmp_path):
    """
    A multi-locus build writes one temporal report per locus. Keying them all
    as "temporal" let each locus overwrite the one before it, so a locus whose
    gate had failed was compared against another locus's verdict, or not at
    all (#12).
    """
    b = tmp_path / "20261001"
    (b / "temporal").mkdir(parents=True)
    (b / "temporal" / "seg2_temporal_signal.json").write_text(
        json.dumps(real_temporal("pass", 0.8, 1e-3))
    )
    (b / "temporal" / "seg6_temporal_signal.json").write_text(
        json.dumps(real_temporal("fail", 0.1, 1e-5))
    )
    assert mod.gate_verdicts(b) == {"temporal:seg2": "pass", "temporal:seg6": "fail"}


def test_a_per_clade_gate_is_still_keyed_by_its_directory(mod, tmp_path):
    b = tmp_path / "20261001"
    (b / "beast" / "seg2").mkdir(parents=True)
    (b / "beast" / "seg2" / "convergence.json").write_text(json.dumps({"verdict": "pass"}))
    assert mod.gate_verdicts(b) == {"convergence:seg2": "pass"}


# --- a multi-locus build compares the same locus (home#525) ------------------

BTV_CONFIG = ROOT / "config" / "pathogen" / "btv.yaml"


def _locus_build(root, date, roots):
    """A dated build with one Auspice dataset per locus; ``roots`` maps locus to root date."""
    b = make_build(root, date, accs=["A"])
    (b / "auspice").mkdir(exist_ok=True)
    for locus, tmrca in roots.items():
        (b / "auspice" / f"btv-phylodynamics_{locus}.json").write_text(json.dumps(auspice(tmrca)))
    return b


def _compare_locus(tmp_path, locus):
    root = tmp_path / "builds" / "btv"
    _locus_build(root, "20260101", {"seg10": 1850.0, "seg2": 1998.0})
    _locus_build(root, "20260201", {"seg10": 1851.0, "seg2": 1999.0})
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG), "--locus", locus]
    argv += ["--build-dir", str(root / "20260201"), "--out-json", str(out_json)]
    rc = cli.main(argv)
    return rc, json.loads(out_json.read_text())


def test_a_multi_locus_compare_uses_the_same_locus_in_the_previous_build(tmp_path):
    """seg2 moved one year; seg10's root of 1850 in the previous build is not its past."""
    rc, doc = _compare_locus(tmp_path, "seg2")
    tmrca = [f for f in doc["findings"] if f["area"] == "tmrca"]
    assert len(tmrca) == 1
    assert "1998.0 -> 1999.0" in tmrca[0]["message"]
    assert doc["verdict"] != "regression"
    assert rc == 0


def test_a_multi_locus_compare_works_for_the_alphabetically_first_locus_too(tmp_path):
    _rc, doc = _compare_locus(tmp_path, "seg10")
    tmrca = [f for f in doc["findings"] if f["area"] == "tmrca"]
    assert "1850.0 -> 1851.0" in tmrca[0]["message"]


def test_no_matching_previous_locus_is_a_note_not_a_guess(tmp_path):
    """The previous build has only other loci: say the TMRCA was not compared."""
    root = tmp_path / "builds" / "btv"
    _locus_build(root, "20260101", {"seg10": 1850.0, "seg6": 1900.0})
    _locus_build(root, "20260201", {"seg10": 1851.0, "seg2": 1999.0})
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG), "--locus", "seg2"]
    argv += ["--build-dir", str(root / "20260201"), "--out-json", str(out_json)]
    assert cli.main(argv) == 0
    doc = json.loads(out_json.read_text())
    tmrca = [f for f in doc["findings"] if f["area"] == "tmrca"]
    assert [f["level"] for f in tmrca] == ["note"]
    assert "could not be compared" in tmrca[0]["message"]


def test_a_single_other_locus_in_the_previous_build_is_not_used_for_a_multi_locus_build(tmp_path):
    """Previous build finished only seg10: seg2's root is not compared against it."""
    root = tmp_path / "builds" / "btv"
    _locus_build(root, "20260101", {"seg10": 1850.0})
    _locus_build(root, "20260201", {"seg10": 1851.0, "seg2": 1999.0})
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG), "--locus", "seg2"]
    argv += ["--build-dir", str(root / "20260201"), "--out-json", str(out_json)]
    assert cli.main(argv) == 0
    doc = json.loads(out_json.read_text())
    tmrca = [f for f in doc["findings"] if f["area"] == "tmrca"]
    assert [f["level"] for f in tmrca] == ["note"]
    assert "could not be compared" in tmrca[0]["message"]


def test_an_unreadable_explicit_previous_is_an_error_not_a_reroute(tmp_path):
    root = tmp_path / "cdv"
    make_build(root, "20260901", accs=["A"], tmrca=1965.0)
    make_build(root, "20261001", accs=["A"])
    cur, bad = tmp_path / "current.json", tmp_path / "broken.json"
    cur.write_text(json.dumps(auspice(1964.8)))
    bad.write_text("{not json")
    argv = ["gates", "compare", "--builds-dir", str(root), "--current", str(cur)]
    assert cli.main([*argv, "--previous", str(bad)]) == 1


# --- a multi-locus build compared in one invocation (home#536) ----------------


def _compare_all_loci(tmp_path, before, after, extra=None, seg6=(1900.0, 1900.5)):
    """Run `gates compare` on btv with no --locus; return (exit code, report).

    ``seg6`` is seg6's root date in the previous and the current build; None
    leaves that build without a seg6 dataset.
    """
    before = {**before, **({"seg6": seg6[0]} if seg6[0] is not None else {})}
    after = {**after, **({"seg6": seg6[1]} if seg6[1] is not None else {})}
    root = tmp_path / "builds" / "btv"
    old, new = _locus_build(root, "20260101", before), _locus_build(root, "20260201", after)
    extra = extra or {}
    for build, per_locus in ((old, extra.get("before")), (new, extra.get("after"))):
        for rel, doc in (per_locus or {}).items():
            (build / rel).parent.mkdir(parents=True, exist_ok=True)
            (build / rel).write_text(json.dumps(doc))
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG)]
    argv += ["--build-dir", str(root / "20260201"), "--out-json", str(out_json)]
    return cli.main(argv), json.loads(out_json.read_text())


def test_a_multi_locus_compare_needs_no_locus_flag_and_covers_every_locus(tmp_path):
    rc, doc = _compare_all_loci(
        tmp_path, {"seg10": 1850.0, "seg2": 1998.0}, {"seg10": 1851.0, "seg2": 1999.0}
    )
    assert rc == 0
    messages = [f["message"] for f in doc["findings"] if f["area"] == "tmrca"]
    assert any("1850.0 -> 1851.0" in m for m in messages)
    assert any("1998.0 -> 1999.0" in m for m in messages)
    assert doc["loci"] == {"seg10": "ok", "seg2": "ok", "seg6": "ok"}
    assert doc["verdict"] == "ok"


def test_a_regression_in_any_one_locus_of_a_multi_locus_build_is_reported(tmp_path):
    """seg2's root moves 40 years and seg10's does not: the build is a regression (home#549)."""
    rc, doc = _compare_all_loci(
        tmp_path, {"seg10": 1850.0, "seg2": 1998.0}, {"seg10": 1850.5, "seg2": 1958.0}
    )
    assert doc["verdict"] == "regression"
    assert doc["loci"] == {"seg10": "ok", "seg2": "regression", "seg6": "ok"}
    hit = [f for f in doc["findings"] if f["level"] == "error"]
    assert [f["locus"] for f in hit] == ["seg2"]
    assert rc == 1


def test_a_regression_in_the_other_locus_is_reported_too(tmp_path):
    """The roll-up does not depend on which locus comes first."""
    rc, doc = _compare_all_loci(
        tmp_path, {"seg10": 1850.0, "seg2": 1998.0}, {"seg10": 1800.0, "seg2": 1998.5}
    )
    assert doc["loci"] == {"seg10": "regression", "seg2": "ok", "seg6": "ok"}
    assert doc["verdict"] == "regression"
    assert rc == 1


def test_a_gate_verdict_that_dropped_in_one_locus_is_charged_to_that_locus(tmp_path):
    extra = {
        "before": {"temporal/seg2_temporal_signal.json": real_temporal("pass", 0.8, 1e-3)},
        "after": {"temporal/seg2_temporal_signal.json": real_temporal("fail", 0.1, 1e-3)},
    }
    rc, doc = _compare_all_loci(
        tmp_path, {"seg10": 1850.0, "seg2": 1998.0}, {"seg10": 1850.5, "seg2": 1998.5}, extra
    )
    assert doc["loci"]["seg2"] == "regression"
    assert doc["loci"]["seg10"] == "ok"
    assert rc == 1


def _seg6_findings(doc):
    return [f for f in doc["findings"] if f.get("locus") == "seg6"]


def test_a_locus_that_lost_its_dataset_is_a_regression(tmp_path):
    """Present before and absent now: the locus and the build regress, exit 1 (home#559)."""
    rc, doc = _compare_all_loci(
        tmp_path,
        {"seg10": 1850.0, "seg2": 1998.0},
        {"seg10": 1850.5, "seg2": 1998.5},
        seg6=(1900.0, None),
    )
    assert doc["loci"] == {"seg10": "ok", "seg2": "ok", "seg6": "regression"}
    assert doc["verdict"] == "regression"
    seg6 = _seg6_findings(doc)
    assert [f["level"] for f in seg6] == ["error"]
    assert "previous build had a dataset for seg6" in seg6[0]["message"]
    assert "current build has none" in seg6[0]["message"]
    assert "no time-scaled tree in either build" not in seg6[0]["message"]
    assert rc == 1


def test_a_locus_that_is_new_in_the_current_build_is_only_a_note(tmp_path):
    """Absent before and present now: a note, and the locus stays ok."""
    rc, doc = _compare_all_loci(
        tmp_path,
        {"seg10": 1850.0, "seg2": 1998.0},
        {"seg10": 1850.5, "seg2": 1998.5},
        seg6=(None, 1900.0),
    )
    assert [f["level"] for f in _seg6_findings(doc)] == ["note"]
    assert doc["loci"]["seg6"] == "ok"
    assert doc["verdict"] == "ok"
    assert rc == 0


def test_a_locus_with_no_dataset_in_either_build_is_only_a_note(tmp_path):
    rc, doc = _compare_all_loci(
        tmp_path,
        {"seg10": 1850.0, "seg2": 1998.0},
        {"seg10": 1850.5, "seg2": 1998.5},
        seg6=(None, None),
    )
    seg6 = _seg6_findings(doc)
    assert [f["level"] for f in seg6] == ["note"]
    assert "no time-scaled tree in either build" in seg6[0]["message"]
    assert doc["loci"]["seg6"] == "ok"
    assert doc["verdict"] == "ok"
    assert rc == 0


def test_a_locus_is_never_compared_with_another_locus_s_dataset(tmp_path):
    """Previous build: seg10 only. Current: seg2 only. seg2 has no past; seg10 lost its dataset."""
    rc, doc = _compare_all_loci(tmp_path, {"seg10": 1850.0}, {"seg2": 1998.0}, seg6=(None, None))
    assert doc["loci"] == {"seg10": "regression", "seg2": "ok", "seg6": "ok"}
    seg2 = [f for f in doc["findings"] if f.get("locus") == "seg2" and f["area"] == "tmrca"]
    assert [f["level"] for f in seg2] == ["note"]
    assert "148" not in seg2[0]["message"]
    seg10 = [f for f in doc["findings"] if f.get("locus") == "seg10" and f["level"] == "error"]
    assert "previous build had a dataset for seg10" in seg10[0]["message"]
    assert rc == 1


def _compare_with_unreadable_seg6(tmp_path, *, seg6_before, seg6_after):
    """Run the compare with seg6's dataset in a build replaced by malformed JSON.

    ``seg6_before`` and ``seg6_after`` are "ok", "broken" or None (no file).
    """
    root = tmp_path / "builds" / "btv"
    roots = {"seg10": 1850.0, "seg2": 1998.0, "seg6": 1900.0}
    builds = []
    for date, state in (("20260101", seg6_before), ("20260201", seg6_after)):
        b = _locus_build(root, date, roots)
        f = b / "auspice" / "btv-phylodynamics_seg6.json"
        if state is None:
            f.unlink()
        elif state == "broken":
            f.write_text("{not json")
        builds.append(b)
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG)]
    argv += ["--build-dir", str(builds[1]), "--out-json", str(out_json)]
    return cli.main(argv), json.loads(out_json.read_text())


def test_an_unreadable_previous_dataset_does_not_hide_a_lost_locus(tmp_path):
    """The file existing, not parsing, decides whether the build had a dataset."""
    rc, doc = _compare_with_unreadable_seg6(tmp_path, seg6_before="broken", seg6_after=None)
    assert doc["loci"]["seg6"] == "regression"
    assert doc["verdict"] == "regression"
    assert "previous build had a dataset for seg6" in _seg6_findings(doc)[0]["message"]
    assert rc == 1


def test_an_unreadable_current_dataset_says_it_cannot_be_read(tmp_path):
    rc, doc = _compare_with_unreadable_seg6(tmp_path, seg6_before="ok", seg6_after="broken")
    seg6 = _seg6_findings(doc)
    assert doc["loci"]["seg6"] == "regression"
    assert "btv-phylodynamics_seg6.json" in seg6[0]["message"]
    assert "cannot be read" in seg6[0]["message"]
    assert "has none" not in seg6[0]["message"]
    assert rc == 1


def test_an_unreadable_previous_dataset_is_a_note_that_says_so(tmp_path):
    rc, doc = _compare_with_unreadable_seg6(tmp_path, seg6_before="broken", seg6_after="ok")
    seg6 = _seg6_findings(doc)
    assert [f["level"] for f in seg6] == ["note"]
    assert "previous dataset" in seg6[0]["message"]
    assert "btv-phylodynamics_seg6.json" in seg6[0]["message"]
    assert "could not be read" in seg6[0]["message"]
    assert "only one build" not in seg6[0]["message"]
    assert doc["loci"]["seg6"] == "ok"
    assert doc["verdict"] == "ok"
    assert rc == 0


def test_r_squared_is_compared_for_each_locus_with_its_locus_tag(tmp_path):
    """seg2's R^2 collapses with its verdict unchanged; seg10 is steady. The warning is seg2's."""
    steady = real_temporal("pass", 0.8, 1e-3)
    extra = {
        "before": {
            "temporal/seg2_temporal_signal.json": steady,
            "temporal/seg10_temporal_signal.json": steady,
        },
        "after": {
            "temporal/seg2_temporal_signal.json": real_temporal("pass", 0.05, 1e-3),
            "temporal/seg10_temporal_signal.json": steady,
        },
    }
    _rc, doc = _compare_all_loci(
        tmp_path, {"seg10": 1850.0, "seg2": 1998.0}, {"seg10": 1850.5, "seg2": 1998.5}, extra
    )
    warns = [f for f in doc["findings"] if f["area"] == "temporal" and f["level"] == "warn"]
    assert [f["locus"] for f in warns] == ["seg2"]
    assert "R^2" in warns[0]["message"]
    assert doc["loci"] == {"seg10": "ok", "seg2": "review", "seg6": "ok"}


def test_a_single_locus_report_keeps_its_old_shape(tmp_path):
    root = tmp_path / "cdv"
    make_build(root, "20261001", accs=["A"])
    make_build(root, "20261101", accs=["A"])
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--builds-dir", str(root), "--out-json", str(out_json)]
    assert cli.main(argv) == 0
    doc = json.loads(out_json.read_text())
    assert "loci" not in doc
    assert all("locus" not in f for f in doc["findings"])


# --- a locus removed from the config is a regression (DR-018, home#565) -------

_BEFORE = {"seg10": 1850.0, "seg2": 1998.0}
_AFTER = {"seg10": 1850.5, "seg2": 1998.5}
_DATASET_PREFIX = "auspice/btv-phylodynamics_"


def _compare_with_extra_before(tmp_path, names):
    """Compare btv builds where the previous build also holds the files ``names``."""
    extra = {"before": {name: auspice(1900.0) for name in names}}
    return _compare_all_loci(tmp_path, _BEFORE, _AFTER, extra=extra, seg6=(1900.0, 1900.5))


@pytest.mark.parametrize("removed", ["seg9", "seg3"])
def test_a_locus_removed_from_the_config_is_a_regression(tmp_path, removed):
    """seg9 is in no config; seg3 is listed but not analysed. Both left the build."""
    rc, doc = _compare_with_extra_before(tmp_path, [f"{_DATASET_PREFIX}{removed}.json"])
    assert doc["verdict"] == "regression"
    assert doc["loci"][removed] == "regression"
    hits = [f for f in doc["findings"] if f.get("locus") == removed]
    assert [f["level"] for f in hits] == ["error"]
    assert f"previous build had a dataset for {removed}" in hits[0]["message"]
    assert rc == 1


@pytest.mark.parametrize(
    "sidecar",
    [
        "btv-phylodynamics_root-sequence.json",
        "btv-phylodynamics_tip-frequencies.json",
        "btv-phylodynamics_measurements.json",
        "btv-phylodynamics_seg9_root-sequence.json",
        "btv-phylodynamics_seg2_tip-frequencies.json",
        "btv-phylodynamics_seg2.20260105-101500.bak.json",
        "btv-phylodynamics_seg9.20260105-101500.bak.json",
    ],
)
def test_a_sidecar_file_of_the_previous_build_is_not_a_regression(tmp_path, sidecar):
    rc, doc = _compare_with_extra_before(tmp_path, [f"auspice/{sidecar}"])
    assert doc["verdict"] == "ok"
    assert set(doc["loci"]) == {"seg10", "seg2", "seg6"}
    assert rc == 0


@pytest.mark.parametrize(
    "stray",
    ["auspice/other-build_seg9.json", "auspice/notes.json", "auspice/btv-phylodynamics.json"],
)
def test_a_file_that_is_not_a_dataset_of_this_build_is_not_a_regression(tmp_path, stray):
    rc, doc = _compare_with_extra_before(tmp_path, [stray])
    assert doc["verdict"] == "ok"
    assert rc == 0


def test_a_removed_locus_gets_its_own_verdict_and_fails_the_exit_code(tmp_path):
    """The removed locus has its own verdict in `loci`, and the exit code is 1."""
    rc, doc = _compare_with_extra_before(tmp_path, [f"{_DATASET_PREFIX}seg9.json"])
    assert doc["loci"] == {"seg10": "ok", "seg2": "ok", "seg6": "ok", "seg9": "regression"}
    assert rc == 1


def test_a_single_locus_build_ignores_other_files_in_the_previous_auspice(tmp_path):
    root = tmp_path / "cdv"
    make_build(root, "20261001", accs=["A"], tmrca=1900.0)
    (root / "20261001" / "auspice" / "cdv_seg9.json").write_text(json.dumps(auspice(1900.0)))
    make_build(root, "20261101", accs=["A"], tmrca=1900.5)
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--builds-dir", str(root), "--out-json", str(out_json)]
    assert cli.main(argv) == 0
    assert "loci" not in json.loads(out_json.read_text())


def _compare_after_loci_were_dropped(tmp_path, kept, before, extra_argv=()):
    """btv config with only ``kept`` analysed; the previous build holds datasets for ``before``."""
    cfg = yaml.safe_load(BTV_CONFIG.read_text())
    for item in cfg["loci"]:
        item["analyse"] = item["name"] in kept
    config = tmp_path / "btv-fewer.yaml"
    config.write_text(yaml.safe_dump(cfg))
    root = tmp_path / "builds" / cfg["id"]
    _locus_build(root, "20260101", dict.fromkeys(before, 1850.0))
    cur = make_build(root, "20260201", accs=["A"])
    (cur / "auspice").mkdir(exist_ok=True)
    for locus in kept:
        name = "btv-phylodynamics" if len(kept) == 1 else f"btv-phylodynamics_{locus}"
        (cur / "auspice" / f"{name}.json").write_text(json.dumps(auspice(1850.5)))
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(config), "--build-dir", str(cur)]
    argv += ["--out-json", str(out_json), *extra_argv]
    return cli.main(argv), json.loads(out_json.read_text())


def test_going_down_to_one_locus_reports_the_locus_that_left(tmp_path):
    """Previous seg2 and seg10, the current config analyses seg2 only (home#565)."""
    rc, doc = _compare_after_loci_were_dropped(tmp_path, ["seg2"], ["seg2", "seg10"])
    assert doc["verdict"] == "regression"
    errors = [f for f in doc["findings"] if f["level"] == "error"]
    assert len(errors) == 1
    assert "seg10" in errors[0]["message"]
    assert "seg2" not in errors[0]["message"]
    assert rc == 1
    # A single-locus report keeps its shape: the locus is named in the message only.
    assert "loci" not in doc
    assert all("locus" not in f for f in doc["findings"])


def test_going_down_from_three_loci_to_one_names_each_locus_that_left(tmp_path):
    rc, doc = _compare_after_loci_were_dropped(tmp_path, ["seg2"], ["seg2", "seg6", "seg10"])
    messages = [f["message"] for f in doc["findings"] if f["level"] == "error"]
    assert len(messages) == 2
    assert "seg6" in messages[0] + messages[1] and "seg10" in messages[0] + messages[1]
    assert rc == 1


def test_a_single_locus_build_with_no_other_dataset_before_stays_clean(tmp_path):
    rc, doc = _compare_after_loci_were_dropped(tmp_path, ["seg2"], ["seg2"])
    assert doc["verdict"] == "ok"
    assert rc == 0


# --- the scan also runs with --previous and --locus (home#565) -----------------


def _previous_file(tmp_path, tmrca=1998.0):
    p = tmp_path / "prev-dataset.json"
    p.write_text(json.dumps(auspice(tmrca)))
    return str(p)


def _errors(doc):
    return [f["message"] for f in doc["findings"] if f["level"] == "error"]


def test_a_removed_locus_is_caught_with_previous_on_a_single_locus_config(tmp_path):
    rc, doc = _compare_after_loci_were_dropped(
        tmp_path, ["seg2"], ["seg2", "seg10"], ["--previous", _previous_file(tmp_path, 1850.0)]
    )
    assert len(_errors(doc)) == 1 and "seg10" in _errors(doc)[0]
    assert "loci" not in doc and all("locus" not in f for f in doc["findings"])
    assert rc == 1


def test_a_removed_locus_is_caught_with_locus_on_a_multi_locus_config(tmp_path):
    rc, doc = _compare_all_loci_with_locus(tmp_path, ["--locus", "seg2"])
    assert len(_errors(doc)) == 1 and "seg9" in _errors(doc)[0]
    assert doc["verdict"] == "regression"
    assert rc == 1


def test_locus_does_not_report_a_locus_that_is_still_in_the_config(tmp_path):
    """seg6 and seg10 are in the config and in both builds; only seg9 left."""
    _, doc = _compare_all_loci_with_locus(tmp_path, ["--locus", "seg2"])
    assert not any("seg6" in m or "seg10" in m for m in _errors(doc))


def test_a_removed_locus_is_caught_with_locus_and_previous_together(tmp_path):
    rc, doc = _compare_all_loci_with_locus(
        tmp_path, ["--locus", "seg2", "--previous", _previous_file(tmp_path)]
    )
    assert len(_errors(doc)) == 1 and "seg9" in _errors(doc)[0]
    assert rc == 1


def _compare_all_loci_with_locus(tmp_path, extra_argv):
    """btv (seg2, seg6, seg10 analysed); the previous build also holds a seg9 dataset."""
    root = tmp_path / "builds" / "btv"
    before = {"seg2": 1998.0, "seg6": 1900.0, "seg10": 1850.0, "seg9": 1800.0}
    _locus_build(root, "20260101", before)
    _locus_build(root, "20260201", {"seg2": 1998.5, "seg6": 1900.5, "seg10": 1850.5})
    out_json = tmp_path / "cmp.json"
    argv = ["gates", "compare", "--config", str(BTV_CONFIG), "--build-dir"]
    argv += [str(root / "20260201"), "--out-json", str(out_json), *extra_argv]
    return cli.main(argv), json.loads(out_json.read_text())
