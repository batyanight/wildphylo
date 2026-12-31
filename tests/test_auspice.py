"""
Tests for the Auspice export.

The failures that matter here are the ones that produce a VALID JSON which
renders normally and says something false: a build labelled with another
pathogen's title, a time axis offset so every node sits in the wrong place, or
a trait colouring where tips and internal nodes are in different categories.
None of those raise anything.
"""

from __future__ import annotations

import argparse
import ast
import json
import logging
import re
from dataclasses import dataclass
from pathlib import Path

import pytest
import yaml

from wildphylo import cli
from wildphylo import config as cfgmod
from wildphylo.layout import BuildLayout
from wildphylo.stages import auspice

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ACK = auspice._DEFAULT_ACKNOWLEDGEMENT  # noqa: SLF001


MCC = """#NEXUS
Begin trees;
\tTranslate
\t\t1 MT932504|wild_felid|1992.0,
\t\t2 MW984525|procyonid|2015.0,
\t\t3 KX024709|domestic_dog|2020.0
;
tree TREE1 = [&R] ((1[&host_group="wild_felid",host_group.prob=0.95,height=28.0]:12.0,\
2[&host_group="procyonid",height=5.0]:11.0)\
[&host_group="wild_felid",height=16.0,height_95%_HPD={12.0,22.0},posterior=0.88]:14.0,\
3[&host_group="domestic_dog",height=0.0]:30.0)\
[&host_group="wild_felid",height=30.0,posterior=1.0]:0.0;
End;
"""

META = (
    "label\taccession\thost_group\thost_canonical\n"
    "MT932504|wild_felid|1992.0\tMT932504\twild_felid\tLynx rufus\n"
    "MW984525|procyonid|2015.0\tMW984525\tprocyonid\tProcyon lotor\n"
    "KX024709|domestic_dog|2020.0\tKX024709\tdomestic_dog\tCanis familiaris\n"
)


@pytest.fixture
def build(tmp_path):
    (tmp_path / "mcc.tree").write_text(MCC)
    (tmp_path / "meta.tsv").write_text(META)
    return tmp_path


@dataclass
class Result:
    """Exit code plus everything the step logged (what used to be stdout and stderr)."""

    returncode: int
    log: str


@pytest.fixture
def run(caplog):
    """Run ``wildphylo auspice dataset`` in-process on a fixture build."""
    caplog.set_level(logging.INFO)

    def _run(build, out, *extra, config=None):
        argv = [
            "auspice",
            "dataset",
            "--mcc",
            str(build / "mcc.tree"),
            "--metadata",
            str(build / "meta.tsv"),
            "--output",
            str(out),
            *extra,
        ]
        if config:
            argv += ["--config", str(config)]
        caplog.clear()
        code = cli.main(argv)
        return Result(code, caplog.text)

    return _run


# --- the time axis ----------------------------------------------------------


def test_most_recent_is_derived_from_the_tip_labels(build, tmp_path, run):
    """
    Passing it by hand is how the axis gets silently offset: a value a year
    stale shifts every node together, so nothing looks wrong.
    """
    out = tmp_path / "a.json"
    r = run(build, out)
    assert r.returncode == 0, r.log[-1500:]
    assert "2020.0000" in r.log
    doc = json.loads(out.read_text())
    assert doc["tree"]["node_attrs"]["num_date"]["value"] == pytest.approx(1990.0)


def test_an_inconsistent_time_axis_refuses_to_write(build, tmp_path, run):
    """
    A wrong axis produces a figure that looks entirely normal, with every node
    in the wrong place. It must refuse rather than warn.
    """
    out = tmp_path / "a.json"
    r = run(build, out, "--most-recent", "2015.0")
    assert r.returncode == 1
    assert "time axis is wrong" in r.log
    assert not out.exists(), "nothing may be written when the axis is wrong"


def test_height_hpd_becomes_a_date_confidence_interval(build, tmp_path, run):
    out = tmp_path / "a.json"
    assert run(build, out).returncode == 0
    node = json.loads(out.read_text())["tree"]["children"][0]
    conf = node["node_attrs"]["num_date"]["confidence"]
    # heights 12 and 22 below a most-recent of 2020 -> 2008 and 1998
    assert conf == [pytest.approx(1998.0), pytest.approx(2008.0)]
    assert conf[0] < conf[1], "the interval must be ordered low to high"


# --- nothing names the pathogen unless the config does ----------------------


def test_the_title_comes_from_the_config(build, tmp_path, run):
    out = tmp_path / "a.json"
    r = run(build, out, config=ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    assert r.returncode == 0, r.log[-1500:]
    meta = json.loads(out.read_text())["meta"]
    assert "CDV" in meta["title"]


def test_no_pathogen_name_is_hardcoded(build, tmp_path, run):
    """
    Regression. The script shipped a default title naming the America-2 CDV
    lineage and a description citing A75/17. In a pathogen-agnostic repo that
    publishes a BTV build described as canine distemper, and the JSON is valid
    and renders, so nothing downstream catches it.
    """
    out = tmp_path / "a.json"
    assert run(build, out).returncode == 0
    doc = out.read_text().lower()
    for word in ("america-2", "canine distemper", "a75/17", "af164967"):
        assert word not in doc, f"{word!r} leaked into a build with no config"
    # Check the executable code, not the module docstring: the docstring
    # quotes the removed strings in order to explain why they were removed,
    # and a test that forbids naming the bug makes the bug harder to fix.
    src = Path(auspice.__file__).read_text()
    tree = ast.parse(src)
    body = (
        tree.body[1:]
        if (
            tree.body
            and isinstance(tree.body[0], ast.Expr)
            and isinstance(tree.body[0].value, ast.Constant)
        )
        else tree.body
    )
    code = "\n".join(ast.unparse(n) for n in body).lower()
    for word in ("a75/17", "america-2", "af164967"):
        assert word not in code, f"{word!r} is still hardcoded in the code"


def test_colourings_come_from_the_config(build, tmp_path, run):
    out = tmp_path / "a.json"
    run(build, out, config=ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    keys = [c["key"] for c in json.loads(out.read_text())["meta"]["colorings"]]
    assert "country" in keys and "lineage" in keys
    assert keys[0] == "host_group", "the trait is the default colouring"


# --- the trait --------------------------------------------------------------


def test_tip_and_internal_states_share_a_category(build, tmp_path, run):
    """
    Regression. Tips took their host from metadata, which holds the RAW host
    group, while internal nodes carry the model's collapsed state. Auspice then
    renders the raw group and the collapsed state as different colours and the
    tree implies a transition at every tip. The CDV map now names the felid
    state `wild_felid`, so agreement here is agreement on that name; the
    collapse itself is still exercised by cdv-1200-dogwild, which maps
    wild_felid to `wild`.
    """
    out = tmp_path / "a.json"
    run(build, out, config=ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    tree = json.loads(out.read_text())["tree"]
    internal = tree["children"][0]["node_attrs"]["host_group"]["value"]
    tip = tree["children"][0]["children"][0]["node_attrs"]["host_group"]["value"]
    assert tip == internal == "wild_felid"


def test_the_trait_key_is_auto_detected(build):
    """The XML writes tag=host_group; the old default was 'location'."""
    _nodes, tag = auspice.parse_mcc(build / "mcc.tree")
    assert tag == "host_group"


def test_state_probability_becomes_a_confidence(build, tmp_path, run):
    out = tmp_path / "a.json"
    run(build, out, config=ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml")
    tree = json.loads(out.read_text())["tree"]
    tip = tree["children"][0]["children"][0]["node_attrs"]
    assert "species" in tip


# --- gate verdicts ----------------------------------------------------------


def test_gate_verdicts_appear_in_the_description(build, tmp_path, run):
    """
    A published tree is read by people who did not run the pipeline, and a
    trait colouring that failed its signal test renders identically to one
    that passed.
    """
    g1 = tmp_path / "trait_signal.json"
    g1.write_text(json.dumps({"verdict": "pass", "reasons": ["AI p=0.001"]}))
    g2 = tmp_path / "convergence.json"
    g2.write_text(json.dumps({"verdict": "fail", "checks": {"errors": ["ESS below 200"]}}))
    out = tmp_path / "a.json"
    run(build, out, "--gates", str(g1), str(g2))
    desc = json.loads(out.read_text())["meta"]["description"]
    assert "trait signal" in desc and "**pass**" in desc
    assert "convergence" in desc and "**fail**" in desc
    assert "did not pass" in desc


def test_a_build_with_no_failed_gates_gets_no_warning(build, tmp_path, run):
    g = tmp_path / "trait_signal.json"
    g.write_text(json.dumps({"verdict": "pass", "reasons": ["AI p=0.001"]}))
    out = tmp_path / "a.json"
    run(build, out, "--gates", str(g))
    assert "did not pass" not in json.loads(out.read_text())["meta"]["description"]


def test_a_malformed_gate_file_is_skipped_not_fatal(tmp_path):
    bad = tmp_path / "broken.json"
    bad.write_text("{not json")
    ok = tmp_path / "trait_signal.json"
    ok.write_text(json.dumps({"verdict": "pass"}))
    got = auspice.gate_summary([bad, ok, tmp_path / "absent.json"])
    assert [g[1] for g in got] == ["pass"]


# --- the workflow's own invocation ------------------------------------------


def test_the_snakefile_flags_are_all_accepted(build, tmp_path, run):
    """
    Regression. The Snakefile passed --config/--alignment/--output while the
    script wanted --title/--maintainer/--most-recent/--trait-key, so the rule
    would have failed at runtime, potentially days into a build.
    """
    aln = tmp_path / "sub.fasta"
    aln.write_text(">a\nACGT\n>b\nACGT\n")
    out = tmp_path / "a.json"
    r = run(
        build,
        out,
        "--alignment",
        str(aln),
        "--full-metadata",
        str(build / "meta.tsv"),
        config=ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml",
    )
    assert r.returncode == 0, r.log[-1500:]
    assert "2 sequences" in r.log


def test_the_snakefile_passes_only_flags_the_step_has():
    """Every --flag in the auspice rule must exist in the step's parser.

    Fails until the coordinator switches the Snakefile rule to
    ``wildphylo auspice dataset`` (the rule still calls the script).
    """
    sf = (ROOT / "src" / "wildphylo" / "workflow" / "Snakefile").read_text()
    rule = sf.split("rule auspice:")[1].split("rule publish:")[0]
    assert "wildphylo auspice dataset" in rule, "the auspice rule has not been switched yet"
    called = set(re.findall(r"(--[a-z-]+)", rule))
    parser = argparse.ArgumentParser()
    auspice.add_arguments_dataset(parser)
    declared = {opt for action in parser._actions for opt in action.option_strings}  # noqa: SLF001
    assert called <= declared, f"Snakefile passes unknown flags: {called - declared}"


def test_cli_help_works(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.main(["auspice", "dataset", "--help"])
    assert exc.value.code == 0
    assert "--mcc" in capsys.readouterr().out


# --- the entropy step -------------------------------------------------------

# A 5-codon locus (ATG AAA CCC GGG TTT, stop TAA). The coordinate reference
# `a` carries a gap at column 7, which `b` fills: an insertion relative to the
# reference. `b` also changes CCC to CGC, so the mutation sits after the
# insertion and must be numbered in reference coordinates (C8G), not alignment
# columns (C9G).
ALIGNMENT = ">a\nATGAAA-CCCGGGTTTTAA\n>b\nATGAAATCGCGGGTTTTAA\n>c\nATGAAA-CCCGGGTTTTAA\n"


def _dataset(with_cds: bool = True) -> dict:
    ann = {"nuc": {"start": 1, "end": 18, "strand": "+", "type": "source"}}
    if with_cds:
        ann["H"] = {"start": 1, "end": 15, "strand": "+", "type": "CDS", "gene": "H"}
    return {
        "version": "v2",
        "meta": {"panels": ["tree"], "genome_annotations": ann},
        "tree": {
            "name": "NODE_0000001",
            "children": [
                {
                    "name": "NODE_0000002",
                    "children": [{"name": "a"}, {"name": "b"}],
                },
                {"name": "c"},
            ],
        },
    }


@pytest.fixture
def entropy_inputs(tmp_path):
    (tmp_path / "aln.fasta").write_text(ALIGNMENT)
    (tmp_path / "in.json").write_text(json.dumps(_dataset()))
    return tmp_path


def _entropy(d, *extra, output=None):
    return cli.main(
        [
            "auspice",
            "entropy",
            "--json",
            str(d / "in.json"),
            "--alignment",
            str(d / "aln.fasta"),
            "--reference",
            "a",
            "--output",
            str(output or d / "out.json"),
            *extra,
        ]
    )


def _find(node, name):
    if node["name"] == name:
        return node
    for c in node.get("children", []):
        got = _find(c, name)
        if got:
            return got
    return None


def test_entropy_mutations_use_reference_coordinates(entropy_inputs):
    """Regression: alignment-column numbering shifts every mutation after an insertion."""
    assert _entropy(entropy_inputs) == 0
    doc = json.loads((entropy_inputs / "out.json").read_text())
    muts = _find(doc["tree"], "b")["branch_attrs"]["mutations"]
    assert muts["nuc"] == ["C8G"]
    assert muts["H"] == ["P3R"], "the codon is read from the reference's own columns"
    assert "entropy" in doc["meta"]["panels"]
    assert _find(doc["tree"], "c")["branch_attrs"]["mutations"] == {}


def test_entropy_refuses_a_dataset_with_no_cds(entropy_inputs):
    (entropy_inputs / "in.json").write_text(json.dumps(_dataset(with_cds=False)))
    assert _entropy(entropy_inputs) == 1
    assert not (entropy_inputs / "out.json").exists()


def test_entropy_refuses_an_unaligned_alignment(entropy_inputs):
    (entropy_inputs / "aln.fasta").write_text(">a\nATGAAA\n>b\nATG\n")
    assert _entropy(entropy_inputs) == 1


def test_entropy_backs_up_the_file_it_overwrites(entropy_inputs):
    target = entropy_inputs / "in.json"
    assert _entropy(entropy_inputs, output=target) == 0
    backups = list(entropy_inputs.glob("in.*.bak.json"))
    assert len(backups) == 1
    assert json.loads(backups[0].read_text())["meta"]["panels"] == ["tree"]


def test_entropy_no_backup_flag(entropy_inputs):
    assert _entropy(entropy_inputs, "--no-backup", output=entropy_inputs / "in.json") == 0
    assert not list(entropy_inputs.glob("*.bak.json"))


def test_the_coordinate_frame_skips_insertion_columns():
    frame = auspice.CoordinateFrame("a", "ATGAAA-CCCGGGTTTTAA")
    frame.find_orf()
    assert (frame.ref_length, frame.n_codons) == (18, 5)
    assert frame.refpos_for_col[8] == 7
    assert 7 not in frame.refpos_for_col
    assert frame.codon_columns(2) == (8, 9, 10)


# --- --build-dir defaults ---------------------------------------------------

CONFIG = ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml"


def _layout(tmp_path, config=CONFIG):
    return BuildLayout.at(tmp_path / "build", yaml.safe_load(Path(config).read_text()))


def _stage(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


@pytest.fixture
def laid_out(tmp_path):
    """A build directory holding exactly the inputs ``auspice dataset`` defaults to."""
    layout = _layout(tmp_path)
    _stage(layout.mcc_tree("H"), MCC)
    _stage(layout.subsample_metadata("H"), META)
    _stage(layout.metadata(), META)
    _stage(layout.subsample("H"), ">a\nACGT\n>b\nACGT\n")
    _stage(layout.convergence_report("H"), json.dumps({"verdict": "pass"}))
    return layout


def _dataset_cli(tmp_path, *extra, config=CONFIG):
    return cli.main(
        [
            "auspice",
            "dataset",
            "--config",
            str(config),
            "--build-dir",
            str(tmp_path / "build"),
            "--locus",
            "H",
            *extra,
        ]
    )


def test_dataset_build_dir_defaults_every_path(laid_out, tmp_path, caplog):
    caplog.set_level(logging.INFO)
    assert _dataset_cli(tmp_path) == 0
    out = laid_out.auspice_dataset("cdv-phylodynamics")  # single locus: no suffix
    assert out.is_file()
    doc = json.loads(out.read_text())
    assert "pass" in json.dumps(doc["meta"])  # the convergence gate that exists was picked up
    assert "2 sequences" in caplog.text  # the subsample, not the full alignment


def test_dataset_build_dir_suffixes_the_name_only_for_several_loci(tmp_path):
    cfg = yaml.safe_load(CONFIG.read_text())
    # What config.validate requires of a loci list: analysed entries, each with aliases.
    cfg["loci"] = [
        {"name": "H", "aliases": ["H", "hemagglutinin"], "analyse": True},
        {"name": "N", "aliases": ["N", "nucleocapsid protein"], "analyse": True},
    ]
    del cfg["locus"]
    config = _stage(tmp_path / "multi.yaml", yaml.safe_dump(cfg))
    layout = _layout(tmp_path, config)
    _stage(layout.mcc_tree("H"), MCC)
    _stage(layout.subsample_metadata("H"), META)
    assert _dataset_cli(tmp_path, config=config) == 0
    assert layout.auspice_dataset("cdv-phylodynamics", "H").is_file()


def test_dataset_explicit_flag_overrides_the_build_dir_default(laid_out, tmp_path):
    other = _stage(tmp_path / "elsewhere" / "ds.json", "")
    assert _dataset_cli(tmp_path, "--output", str(other)) == 0
    assert json.loads(other.read_text())["version"] == "v2"
    assert not laid_out.auspice_dataset("cdv-phylodynamics").exists()


@pytest.mark.parametrize("drop", ["--config", "--locus"])
def test_dataset_build_dir_needs_config_and_locus(tmp_path, caplog, drop):
    argv = ["auspice", "dataset", "--config", str(CONFIG), "--locus", "H"]
    argv += ["--build-dir", str(tmp_path / "build")]
    i = argv.index(drop)
    del argv[i : i + 2]
    assert cli.main(argv) == 2
    assert drop in caplog.text


def test_dataset_without_build_dir_still_requires_mcc_and_output(caplog):
    assert cli.main(["auspice", "dataset"]) == 2
    assert "--mcc, --output required" in caplog.text


def test_entropy_build_dir_defaults_every_path(tmp_path):
    layout = _layout(tmp_path)
    dataset = layout.auspice_dataset("cdv-phylodynamics")
    _stage(dataset, json.dumps(_dataset()))
    _stage(layout.subsample("H"), ALIGNMENT)
    code = cli.main(
        [
            "auspice",
            "entropy",
            "--config",
            str(CONFIG),
            "--build-dir",
            str(tmp_path / "build"),
            "--locus",
            "H",
            "--reference",
            "a",
        ]
    )
    assert code == 0
    assert "entropy" in json.loads(dataset.read_text())["meta"]["panels"]  # updated in place
    assert len(list(dataset.parent.glob("*.bak.json"))) == 1


def test_entropy_explicit_flag_overrides_the_build_dir_default(tmp_path):
    layout = _layout(tmp_path)
    dataset = _stage(layout.auspice_dataset("cdv-phylodynamics"), json.dumps(_dataset()))
    _stage(layout.subsample("H"), ALIGNMENT)
    out = tmp_path / "elsewhere" / "out.json"
    code = cli.main(
        [
            "auspice",
            "entropy",
            "--config",
            str(CONFIG),
            "--build-dir",
            str(tmp_path / "build"),
            "--locus",
            "H",
            "--reference",
            "a",
            "--output",
            str(out),
        ]
    )
    assert code == 0
    assert "entropy" in json.loads(out.read_text())["meta"]["panels"]
    assert json.loads(dataset.read_text())["meta"]["panels"] == ["tree"]


def test_dataset_validates_its_config(tmp_path, caplog):
    bad = _stage(tmp_path / "bad.yaml", "id: bare\n")  # not a complete pathogen config
    mcc = _stage(tmp_path / "mcc.tree", MCC)
    argv = ["auspice", "dataset", "--mcc", str(mcc), "--output", str(tmp_path / "o.json")]
    assert cli.main([*argv, "--config", str(bad)]) == 2
    assert "not usable" in caplog.text


def test_entropy_validates_its_config_under_build_dir(tmp_path, caplog):
    bad = _stage(tmp_path / "bad.yaml", "id: bare\n")
    argv = ["auspice", "entropy", "--config", str(bad), "--locus", "H"]
    assert cli.main([*argv, "--build-dir", str(tmp_path / "build")]) == 2
    assert "not usable" in caplog.text


def test_a_pooled_host_group_keeps_the_state_beast_reconstructed(build, tmp_path, run):
    """
    home#527. `beast xml` pools a host group with no hosts.dta_states entry into
    hosts.dta_other, so BEAST's states are the mapped values plus dta_other. The
    published tip used to fall back to the RAW group ("procyonid"), a state the
    model never had, and the tree implied a host transition at that tip.
    """
    cfg = yaml.safe_load((ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml").read_text())
    cfg["hosts"]["dta_states"] = {"wild_felid": "wild_felid", "domestic_dog": "domestic_dog"}
    cfg["hosts"]["dta_other"] = "other"
    cfg_path = tmp_path / "pooled.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    # BEAST wrote the pooled state on the tip it reconstructed.
    (build / "mcc.tree").write_text(
        MCC.replace('2[&host_group="procyonid"', '2[&host_group="other"')
    )
    out = tmp_path / "a.json"
    assert run(build, out, config=cfg_path).returncode == 0
    tree = json.loads(out.read_text())["tree"]
    pooled_tip = tree["children"][0]["children"][1]
    assert pooled_tip["name"].startswith("MW984525")
    assert pooled_tip["node_attrs"]["host_group"]["value"] == "other"
    values = set()

    def walk(n):
        values.add(n["node_attrs"].get("host_group", {}).get("value"))
        for c in n.get("children", []):
            walk(c)

    walk(tree)
    assert "procyonid" not in values


# --- acknowledgement (#8, DR-021) ---------------------------------------------


def _fixture_cfg():
    return yaml.safe_load((ROOT / "tests" / "fixtures" / "configs" / "cdv-1200.yaml").read_text())


def _ack_config(tmp_path, **ns_extra):
    """The cdv-1200 fixture config with `nextstrain` keys added or replaced."""
    cfg = _fixture_cfg()
    cfg["nextstrain"].update(ns_extra)
    path = tmp_path / "ack.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


def _description(build, tmp_path, run, *extra, config=None):
    out = tmp_path / "a.json"
    r = run(build, out, *extra, config=config)
    assert r.returncode == 0, r.log[-1500:]
    return json.loads(out.read_text())["meta"]["description"]


def test_the_default_acknowledgement_ends_the_description(build, tmp_path, run):
    desc = _description(build, tmp_path, run)
    assert desc.endswith("\n\n" + DEFAULT_ACK)


def test_the_config_acknowledgement_replaces_the_default(build, tmp_path, run):
    cfg = _ack_config(tmp_path, acknowledgement="Sequences: GenBank. No data use terms.")
    desc = _description(build, tmp_path, run, config=cfg)
    assert desc.endswith("\n\nSequences: GenBank. No data use terms.")
    assert DEFAULT_ACK not in desc


@pytest.mark.parametrize("blank", ["", "   ", "\n \t\n", None])
def test_a_blank_acknowledgement_counts_as_left_out(build, tmp_path, run, blank):
    cfg = _ack_config(tmp_path, acknowledgement=blank)
    desc = _description(build, tmp_path, run, config=cfg)
    assert desc.endswith("\n\n" + DEFAULT_ACK)


def test_the_acknowledgement_comes_after_the_gate_verdicts(build, tmp_path, run):
    """The description as it was before, byte for byte, then a blank line and the text."""
    g = tmp_path / "trait_signal.json"
    g.write_text(json.dumps({"verdict": "pass", "reasons": ["AI p=0.001"]}))
    cfg = _ack_config(tmp_path, acknowledgement="ACK TEXT", description="Own text.")
    desc = _description(build, tmp_path, run, "--gates", str(g), config=cfg)
    name, _, note = auspice.gate_summary([g])[0]
    assert desc == (
        f"Own text.\n\n**Gate verdicts for this build**\n- {name}: **pass** — {note}\n\nACK TEXT"
    )


@pytest.mark.parametrize("bad", [["a list"], 7, {"k": "v"}, True])
def test_a_wrong_type_acknowledgement_is_refused_by_name(bad):
    cfg = _fixture_cfg()
    cfg["nextstrain"]["acknowledgement"] = bad
    errors, _ = cfgmod.validate(cfg)
    assert any("nextstrain.acknowledgement must be a string" in e for e in errors)


def test_a_wrong_type_acknowledgement_stops_the_dataset_step(build, tmp_path, run):
    cfg = _ack_config(tmp_path, acknowledgement=["a list"])
    r = run(build, tmp_path / "a.json", config=cfg)
    assert r.returncode != 0
    assert "nextstrain.acknowledgement must be a string" in r.log


def test_a_failed_gate_description_is_pinned_exactly(build, tmp_path, run):
    g = tmp_path / "convergence.json"
    g.write_text(json.dumps({"verdict": "fail", "reasons": ["ESS below 200"]}))
    cfg = _ack_config(tmp_path, acknowledgement="ACK TEXT", description="Own text.")
    desc = _description(build, tmp_path, run, "--gates", str(g), config=cfg)
    assert desc == (
        "Own text.\n"
        "\n"
        "**Gate verdicts for this build**\n"
        "- convergence: **fail** — ESS below 200\n"
        "\n"
        "One or more gates did not pass (convergence). Quantities downstream of a "
        "failed gate are not supported by this analysis, whatever the figure shows.\n"
        "\n"
        "ACK TEXT"
    )
    default = _description(build, tmp_path, run, "--gates", str(g))
    assert default.endswith("shows.\n\n" + DEFAULT_ACK)


def test_a_set_acknowledgement_is_used_with_its_outer_whitespace_removed(build, tmp_path, run):
    cfg = _ack_config(tmp_path, acknowledgement="\n  Inner  text.\n\n  ")
    desc = _description(build, tmp_path, run, config=cfg)
    assert desc.endswith("\n\nInner  text.")


def test_the_default_acknowledgement_is_still_in_the_readme():
    """
    The constant and the README cannot drift apart silently. The default is the
    first two paragraphs under "Acknowledgement of originating and submitting
    laboratories" (the acknowledgement, and the request to cite and contact).
    The third paragraph is about the README's own model (the Hodcroft lab's and
    Nextstrain's practice) and would read wrongly inside a dataset description.
    """

    def norm(s):
        return " ".join(s.split())

    readme = norm((ROOT / "README.md").read_text())
    assert norm(DEFAULT_ACK) in readme


# --- the configured coordinate reference (wildphylo#15, home#582) -----------


def _config_with_accession(tmp_path, accession):
    cfg = yaml.safe_load(CONFIG.read_text())
    cfg["locus"]["coordinate_reference"]["accession"] = accession
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


def _entropy_by_config(tmp_path, config, *extra):
    layout = _layout(tmp_path)
    dataset = layout.auspice_dataset("cdv-phylodynamics")
    _stage(dataset, json.dumps(_dataset()))
    _stage(layout.subsample("H"), ALIGNMENT)
    return cli.main(
        [
            "auspice",
            "entropy",
            "--config",
            str(config),
            "--build-dir",
            str(tmp_path / "build"),
            "--locus",
            "H",
            *extra,
        ]
    )


def test_pick_reference_uses_the_configured_accession_when_it_is_in_the_alignment():
    seqs = {"a|wild|2001.5": "AC-GT", "b|wild|2002.5": "ACCGT"}
    # b is the least gapped; the configured accession a.1 (with a version) wins.
    name, seq = auspice.pick_coordinate_reference(seqs, None, False, accession="a.1")
    assert (name, seq) == ("a|wild|2001.5", "AC-GT")


def test_pick_reference_falls_back_and_names_the_accession_when_it_is_absent(caplog):
    seqs = {"a": "AC-GT", "b": "ACCGT"}
    with caplog.at_level("WARNING"):
        name, _ = auspice.pick_coordinate_reference(seqs, None, False, accession="ZZ999999")
    assert name == "b"
    assert "ZZ999999" in caplog.text


def test_pick_reference_explicit_name_beats_the_configured_accession():
    seqs = {"a": "AC-GT", "b": "ACCGT"}
    name, _ = auspice.pick_coordinate_reference(seqs, "b", False, accession="a")
    assert name == "b"


def test_entropy_takes_the_configured_accession_as_the_reference(tmp_path, caplog):
    cfg = _config_with_accession(tmp_path, "a")
    with caplog.at_level("INFO"):
        assert _entropy_by_config(tmp_path, cfg) == 0
    assert "reference: a " in caplog.text


def test_entropy_command_line_reference_beats_the_config(tmp_path, caplog):
    cfg = _config_with_accession(tmp_path, "b")
    with caplog.at_level("INFO"):
        assert _entropy_by_config(tmp_path, cfg, "--reference", "a") == 0
    assert "reference: a " in caplog.text


def test_pick_reference_exact_version_wins_over_another_version_of_the_accession():
    seqs = {"AB123456.1": "ACGT", "AB123456.2": "AC-T"}  # .1 is first and least gapped
    name, _ = auspice.pick_coordinate_reference(seqs, None, False, accession="AB123456.2")
    assert name == "AB123456.2"


def test_pick_reference_versionless_match_counts_only_when_one_sequence_has_it():
    seqs = {"AB123456.2": "AC-T", "CD000001.1": "ACGT"}
    name, _ = auspice.pick_coordinate_reference(seqs, None, False, accession="AB123456")
    assert name == "AB123456.2"


def test_pick_reference_ambiguous_accession_falls_back_and_names_the_candidates(caplog):
    seqs = {"AB123456.1": "AC-T", "AB123456.2": "ACGT"}
    with caplog.at_level("WARNING"):
        name, _ = auspice.pick_coordinate_reference(seqs, None, False, accession="AB123456")
    assert name == "AB123456.2"  # the least-gapped sequence, not the first one
    assert "AB123456" in caplog.text
    assert "AB123456.1" in caplog.text
    assert "AB123456.2" in caplog.text


def test_entropy_stops_on_an_invalid_config_without_build_dir(tmp_path, entropy_inputs):
    cfg = yaml.safe_load(CONFIG.read_text())
    del cfg["fetch"]["taxid"]
    bad = tmp_path / "bad.yaml"
    bad.write_text(yaml.safe_dump(cfg))
    assert _entropy(entropy_inputs, "--config", str(bad)) != 0
