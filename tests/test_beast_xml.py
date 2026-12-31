"""
Tests for `wildphylo beast xml` and wildphylo.beastxml.

The original baked one model into a single f-string — HKY+G4, relaxed lognormal
clock, constant-size coalescent — and defaulted the clock rate to 7.46e-4, a CDV
H-gene value, whatever pathogen was running. Every config declaration was
ignored. These tests exist to keep that from coming back.
"""

import contextlib
import io
import json
import logging
import random
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]

from wildphylo import cli  # noqa: E402
from wildphylo.beastxml import (  # noqa: E402
    clock_blocks,
    resolve_clock_rate,
    tip_date_blocks,
    tree_prior_blocks,
)

MEASURED = 5.12e-4


@pytest.fixture(scope="module")
def aln(tmp_path_factory):
    d = tmp_path_factory.mktemp("beast")
    rng = random.Random(5)
    rows = []
    for i in range(30):
        date = 1995 + rng.random() * 28
        host = "procyonid" if i % 3 else "wild_canid"
        seq = "".join(rng.choice("ACGT") for _ in range(600))
        rows.append(f">ACC{i:05d}|{host}|{date:.3f}\n{seq}\n")
    p = d / "aln.fasta"
    p.write_text("".join(rows))
    return p


@pytest.fixture(scope="module")
def report(tmp_path_factory):
    p = tmp_path_factory.mktemp("rep") / "ts.json"
    p.write_text(
        json.dumps({"regressions": [{"slope": MEASURED, "r_squared": 0.8, "x_intercept": 1976.0}]})
    )
    return p


def cfg_variant(tmp_path, **beast):
    c = yaml.safe_load((ROOT / "tests/fixtures/configs/cdv.yaml").read_text())
    c["beast"].update(beast)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(c, sort_keys=False))
    return p


def run_cli(*argv):
    """Run ``wildphylo <argv>`` in-process; return exit code, stdout and stderr."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = cli.main([str(a) for a in argv])
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else 1
            if isinstance(exc.code, str):
                err.write(exc.code)
    return SimpleNamespace(returncode=code, stdout=out.getvalue(), stderr=err.getvalue())


@pytest.fixture
def day_meta(tmp_path):
    """Metadata in which every aln tip is day-precision with zero uncertainty.

    Under an interval config the XML needs this much to be written at all (a
    config with no uncertainty data is refused). With it there is nothing to
    sample, so a test that passes it keeps fixed tip dates. Tests that run an
    interval config pass it explicitly with --metadata.
    """
    p = tmp_path / "day-meta.tsv"
    rows = ["accession\tdate_precision\tdate_uncertainty_years"]
    rows += [f"ACC{i:05d}\tday\t0.0" for i in range(30)]
    p.write_text("\n".join(rows) + "\n")
    return p


def run(aln, out, *extra):
    return run_cli(
        "beast",
        "xml",
        "--aln",
        aln,
        "--out-xml",
        out,
        "--out-traits",
        out.with_suffix(".traits.txt"),
        "--chain",
        "100000",
        *extra,
    )


# --- clock rate provenance --------------------------------------------------


def test_config_rate_wins_when_declared():
    cfg = {"beast": {"clock_rate_prior": 7.46e-4, "clock_rate_source": "Panzera et al."}}
    rate, note = resolve_clock_rate(cfg, MEASURED)
    assert rate == pytest.approx(7.46e-4)
    assert "Panzera" in note


def test_measured_slope_used_when_config_has_none():
    """
    The default that matters for a new pathogen: centre the prior on THIS
    dataset rather than inheriting a rate from another virus.
    """
    rate, note = resolve_clock_rate({"beast": {"clock_rate_prior": None}}, MEASURED)
    assert rate == pytest.approx(MEASURED)
    assert "measured" in note


def test_per_locus_rate_overrides_the_pathogen_rate():
    cfg = {"beast": {"clock_rate_prior": 7.46e-4, "clock_rate_source": "x"}}
    locus = {"clock_rate_prior": 4.26e-4, "clock_rate_source": "Seg-10"}
    rate, note = resolve_clock_rate(cfg, None, locus)
    assert rate == pytest.approx(4.26e-4)
    assert "Seg-10" in note


def test_no_rate_anywhere_is_an_error():
    """Silently inventing a rate is the failure mode this prevents."""
    with pytest.raises(ValueError, match="no clock rate"):
        resolve_clock_rate({"beast": {"clock_rate_prior": None}}, None)


def test_time_scaled_slope_is_rejected(aln, tmp_path, day_meta):
    """
    A slope of ~1.0 comes from a time-scaled tree and is a units check, not a
    rate. Using it would centre the clock on 1.0 subs/site/year.
    """
    rep = tmp_path / "t.json"
    rep.write_text(json.dumps({"regressions": [{"slope": 1.002}]}))
    cfg = cfg_variant(tmp_path, clock_rate_prior=None, clock_rate_source=None)
    r = run(
        aln, tmp_path / "x.xml", "--config", cfg, "--temporal-report", rep, "--metadata", day_meta
    )
    assert "not a substitution rate" in r.stdout
    assert r.returncode == 1  # nothing left to centre the prior on


# --- the safety gate --------------------------------------------------------


def test_prior_disagreeing_with_data_refuses_to_write(aln, report, tmp_path, day_meta):
    """
    A prior 49x off the measured slope is what a rate copied from the wrong
    pathogen looks like. Writing the XML anyway would burn days of compute on
    an answer determined by the prior.
    """
    cfg = cfg_variant(tmp_path, clock_rate_prior=2.5e-2)
    out = tmp_path / "bad.xml"
    r = run(aln, out, "--config", cfg, "--temporal-report", report, "--metadata", day_meta)
    assert r.returncode == 1
    assert not out.exists(), "an XML was written despite the gate failing"


def test_agreeing_prior_passes(aln, report, tmp_path, day_meta):
    cfg = cfg_variant(tmp_path, clock_rate_prior=6.0e-4)
    out = tmp_path / "ok.xml"
    r = run(aln, out, "--config", cfg, "--temporal-report", report, "--metadata", day_meta)
    assert r.returncode == 0, r.stderr[-800:]
    assert out.is_file()


# --- model blocks actually change the XML -----------------------------------


@pytest.mark.parametrize(
    ("prior", "marker"),
    [
        ("coalescent_constant", "CoalescentConstant"),
        ("coalescent_skyline", "BayesianSkyline"),
        ("birth_death", "BirthDeath"),
    ],
)
def test_tree_prior_is_honoured(aln, tmp_path, prior, marker, day_meta):
    """
    A constant-size coalescent assumes a stable, randomly sampled population.
    The CDV clade holding the 1994 Serengeti epidemic has 29 of 82 tips from
    one outbreak year — the wrong model, and the config has to be able to say so.
    """
    cfg = cfg_variant(tmp_path, tree_prior=prior)
    out = tmp_path / f"{prior}.xml"
    r = run(aln, out, "--config", cfg, "--metadata", day_meta)
    assert r.returncode == 0, r.stderr[-800:]
    text = out.read_text()
    assert marker in text
    ET.fromstring(text)


@pytest.mark.parametrize(
    ("model", "marker"),
    [
        ("relaxed_lognormal", "UCRelaxedClockModel"),
        ("strict", "StrictClockModel"),
    ],
)
def test_clock_model_is_honoured(aln, tmp_path, model, marker, day_meta):
    cfg = cfg_variant(tmp_path, clock_model=model)
    out = tmp_path / f"{model}.xml"
    assert run(aln, out, "--config", cfg, "--metadata", day_meta).returncode == 0
    assert marker in out.read_text()


def test_every_tree_prior_produces_well_formed_xml(aln, tmp_path, day_meta):
    for prior in ("coalescent_constant", "coalescent_skyline", "birth_death"):
        cfg = cfg_variant(tmp_path, tree_prior=prior)
        out = tmp_path / f"wf_{prior}.xml"
        assert run(aln, out, "--config", cfg, "--metadata", day_meta).returncode == 0
        ET.parse(out)


def test_unknown_tree_prior_is_rejected():
    with pytest.raises(ValueError, match="unknown tree prior"):
        tree_prior_blocks("magic", "p", 30)


@pytest.mark.parametrize("bad", ["Strict", "relaxed_exponential", ""])
def test_unknown_clock_model_is_rejected(bad):
    with pytest.raises(ValueError, match="unknown clock model"):
        clock_blocks(bad, "p", 1e-3, 30)


def test_clock_block_reports_which_model_to_reference():
    assert clock_blocks("strict", "p", 1e-3, 30)["ref"].startswith("StrictClock")
    assert clock_blocks("relaxed_lognormal", "p", 1e-3, 30)["ref"].startswith("RelaxedClock")


def test_relaxed_clock_rate_categories_scale_with_tips():
    """One category per branch: 2n-2 for an unrooted tree of n tips."""
    assert 'dimension="58"' in clock_blocks("relaxed_lognormal", "p", 1e-3, 30)["state"]


def test_skyline_groups_scale_down_for_small_datasets():
    """5 groups on 30 tips over-parameterises; the block has to adapt."""
    small = tree_prior_blocks("coalescent_skyline", "p", 30)["state"]
    large = tree_prior_blocks("coalescent_skyline", "p", 400)["state"]
    assert 'dimension="2"' in small
    assert 'dimension="5"' in large


# --- sampled tip dates ------------------------------------------------------

DATES = {"A|x|2001.5": 2001.5, "B|x|2010.5": 2010.5, "C|x|2020.0": 2020.0}


def test_interval_policy_adds_a_tip_date_operator():
    blocks = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5}, DATES)
    assert "TipDatesRandomWalker" in blocks["operators"]
    assert blocks["n_sampled"] == 1


def test_midpoint_policy_adds_nothing():
    blocks = tip_date_blocks("midpoint", "p", {"A|x|2001.5": 0.5}, DATES)
    assert blocks["operators"] == ""


def test_each_sampled_tip_is_bounded_by_its_own_uncertainty():
    """
    THE regression. The first version emitted a bare TipDatesRandomWalker with
    a fixed window and no bounds, so a tip's date could wander without limit —
    worse than a midpoint, which is at least wrong in a known, bounded way.
    BEAST gave it away by tuning toward a 24-year proposal window for tips
    whose real uncertainty is half a year.
    """
    blocks = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5}, DATES)
    assert "MRCAPrior" in blocks["priors"]
    import re

    lo, hi = map(float, re.search(r'lower="([\d.]+)" upper="([\d.]+)"', blocks["priors"]).groups())
    # height measured back from the most recent sample (2020.0)
    assert hi - lo == pytest.approx(1.0, abs=1e-4)  # +/- 0.5 yr
    assert lo == pytest.approx(2020.0 - 2002.0, abs=1e-4)


def test_bounds_scale_with_the_uncertainty():
    tight = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.04}, DATES)
    wide = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5}, DATES)
    import re

    def span(b):
        lo, hi = map(float, re.search(r'lower="([\d.]+)" upper="([\d.]+)"', b["priors"]).groups())
        return hi - lo

    assert span(tight) < span(wide)
    assert span(tight) == pytest.approx(0.08, abs=1e-4)


def test_no_tip_height_can_go_negative():
    """The most recent tip cannot sit above itself."""
    blocks = tip_date_blocks("interval", "p", {"C|x|2020.0": 0.5}, DATES)
    import re

    lo = float(re.search(r'lower="([\d.]+)"', blocks["priors"]).group(1))
    assert lo >= 0.0


def test_proposal_window_is_not_left_to_the_tuner():
    """
    A window far larger than the bound just wastes steps being rejected at the
    boundary. It should track the uncertainty.
    """
    blocks = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5, "B|x|2010.5": 0.5}, DATES)
    import re

    w = float(re.search(r'windowSize="([\d.]+)"', blocks["operators"]).group(1))
    assert w <= 0.5


def test_tip_dates_are_logged_so_convergence_can_be_checked():
    """
    Sampled tip dates mix slowly. If they are not in the trace, nobody can
    check their ESS and the warning in check_convergence has nothing to read.
    """
    blocks = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5}, DATES)
    assert "tipdate." in blocks["log"]


def test_no_dates_supplied_means_no_sampling():
    """Without dates the bounds cannot be computed; silently sampling unbounded
    is the bug this replaced."""
    blocks = tip_date_blocks("interval", "p", {"A|x|2001.5": 0.5}, None)
    assert blocks["n_sampled"] == 0
    assert blocks["operators"] == ""


def write_meta(tmp_path, *, uncertainty, precision="year", drop_column=False):
    """Curated metadata for the aln fixture's 30 accessions (ACC00000..ACC00029)."""
    rows = ["accession\tdate_precision\tdate_uncertainty_years"]
    for i in range(30):
        u = uncertainty(i) if callable(uncertainty) else uncertainty
        pr = precision(i) if callable(precision) else precision
        rows.append(f"ACC{i:05d}\t{pr}\t{u}")
    if drop_column:
        rows = [r.rsplit("\t", 1)[0] for r in rows]
    p = tmp_path / "meta.tsv"
    p.write_text("\n".join(rows) + "\n")
    return p


def test_interval_without_metadata_refuses(aln, tmp_path):
    """
    The silent path: interval config, no uncertainty to sample. Writing fixed
    midpoints here reports an HPD narrower than the data support, with no
    failure to notice afterwards. It must stop, and name the missing input.
    """
    cfg = cfg_variant(tmp_path)  # cdv.yaml already sets interval
    out = tmp_path / "i.xml"
    r = run_cli(
        "beast",
        "xml",
        "--aln",
        aln,
        "--out-xml",
        out,
        "--out-traits",
        out.with_suffix(".traits.txt"),
        "--chain",
        "100000",
        "--config",
        cfg,
    )  # no --metadata: run() would supply the default
    assert r.returncode == 1
    assert "--metadata" in r.stdout + r.stderr
    assert not out.exists(), "an XML with fixed tip dates was written from an interval config"


def test_interval_metadata_without_uncertainty_column_refuses(aln, tmp_path):
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty=0, drop_column=True)
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 1
    assert "date_uncertainty_years" in r.stdout + r.stderr
    assert str(meta) in r.stdout + r.stderr
    assert not out.exists()


def test_interval_with_all_zero_uncertainty_on_year_dates_refuses(aln, tmp_path):
    """A column present with zeros is the same silent failure under a header:
    year-only tips have a real window, so zero means the value was lost."""
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty=0.0, precision="year")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 1
    assert not out.exists()


def test_interval_with_all_empty_uncertainty_refuses(aln, tmp_path):
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty="", precision="year")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 1
    assert not out.exists()


def test_interval_all_day_precision_tips_pass_with_nothing_to_sample(aln, tmp_path):
    """A build of only day-resolution dates has nothing to sample and is not a
    mistake: the zeros are the true uncertainty, and the precision says so."""
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty=0.0, precision="day")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 0, r.stdout + r.stderr
    assert out.exists()


def test_interval_with_uncertainty_still_samples_tip_dates(aln, tmp_path):
    """The normal interval path is unchanged: imprecise tips get sampled dates."""
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty=0.5, precision="year")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "tipdate." in out.read_text()


# --- date randomisation -----------------------------------------------------


def test_single_replicate_mode_writes_one_file(aln, tmp_path, day_meta):
    out = tmp_path / "drt3.xml"
    cfg = cfg_variant(tmp_path)
    r = run(aln, out, "--config", cfg, "--replicate", 3, "--metadata", day_meta)
    assert r.returncode == 0, r.stderr[-800:]
    text = out.read_text()
    assert "DATE-RANDOMISED REPLICATE 3" in text
    ET.fromstring(text)


def test_replicates_differ_from_each_other(aln, tmp_path, day_meta):
    cfg = cfg_variant(tmp_path)
    run(aln, tmp_path / "r1.xml", "--config", cfg, "--replicate", 1, "--metadata", day_meta)
    run(aln, tmp_path / "r2.xml", "--config", cfg, "--replicate", 2, "--metadata", day_meta)
    assert (tmp_path / "r1.xml").read_text() != (tmp_path / "r2.xml").read_text()


def test_randomised_replicate_does_not_sample_tip_dates(aln, tmp_path, day_meta):
    """
    The DRT asks whether the REAL dates carry signal. Sampling shuffled dates
    within their windows would blur the very thing being tested.
    """
    cfg = cfg_variant(tmp_path)
    out = tmp_path / "drt1.xml"
    run(aln, out, "--config", cfg, "--replicate", 1, "--metadata", day_meta)
    assert "TipDatesRandomWalker" not in out.read_text()


# --- provenance in the output -----------------------------------------------


def test_xml_header_records_where_the_rate_came_from(aln, report, tmp_path, day_meta):
    """
    An uncited rate in a generated file is how an assumption becomes a result.
    The header has to say which it was.
    """
    cfg = cfg_variant(tmp_path, clock_rate_prior=None, clock_rate_source=None)
    out = tmp_path / "prov.xml"
    assert (
        run(
            aln, out, "--config", cfg, "--temporal-report", report, "--metadata", day_meta
        ).returncode
        == 0
    )
    header = out.read_text()[:1200]
    assert "rate provenance" in header
    assert "measured root-to-tip" in header


# --- --build-dir defaults ---------------------------------------------------


@pytest.fixture
def build(aln, tmp_path, day_meta):
    """A build dir for the cdv fixture config holding the locus H subsample."""
    from wildphylo.layout import BuildLayout

    cfg = cfg_variant(tmp_path)
    layout = BuildLayout.at(
        tmp_path / "builds" / "cdv" / "20260101", yaml.safe_load(cfg.read_text())
    )
    sub = layout.subsample("H")
    sub.parent.mkdir(parents=True)
    sub.write_text(aln.read_text())
    # The subsample's metadata, as the subsample step writes it; the xml step
    # reads it from the build dir when --metadata is not given.
    layout.subsample_metadata("H").write_text(day_meta.read_text())
    return cfg, layout


def test_build_dir_places_a_chain_xml_and_traits_by_seed(build):
    cfg, layout = build
    r = run_cli(
        "beast",
        *("xml", "--config", cfg, "--build-dir", layout.root, "--locus", "H"),
        *("--seed", 12345, "--chain", 100000),
    )
    assert r.returncode == 0, r.stderr[-800:]
    ET.fromstring(layout.beast_xml("H", "12345").read_text())
    assert layout.beast_traits("H", "12345").is_file()


def test_build_dir_places_a_drt_replicate_by_rep(build):
    cfg, layout = build
    r = run_cli(
        "beast",
        *("xml", "--config", cfg, "--build-dir", layout.root, "--locus", "H"),
        *("--randomize-dates", "--replicate", 2, "--chain", 100000),
    )
    assert r.returncode == 0, r.stderr[-800:]
    out = layout.drt_xml("H", "2")
    assert "DATE-RANDOMISED REPLICATE 2" in out.read_text()
    assert sorted(p.name for p in out.parent.iterdir()) == [out.name], "no undeclared traits file"
    r = run_cli(
        "beast",
        *("xml", "--config", cfg, "--build-dir", layout.root, "--locus", "H"),
        *("--rep", 3, "--chain", 100000),
    )
    assert r.returncode == 0, r.stderr[-800:]
    assert "DATE-RANDOMISED REPLICATE 3" in layout.drt_xml("H", "3").read_text()


def test_explicit_out_xml_overrides_the_build_dir_default(build, tmp_path):
    cfg, layout = build
    out = tmp_path / "elsewhere" / "x.xml"
    r = run_cli(
        "beast",
        *("xml", "--config", cfg, "--build-dir", layout.root, "--locus", "H"),
        *("--seed", 1, "--chain", 100000, "--out-xml", out),
    )
    assert r.returncode == 0, r.stderr[-800:]
    assert out.is_file()
    assert not layout.beast_xml("H", "1").exists()
    assert layout.beast_traits("H", "1").is_file(), "the traits default still applies"


def test_build_dir_xml_needs_locus_and_seed(build, caplog):
    cfg, layout = build
    caplog.set_level(logging.ERROR, logger="wildphylo")
    r = run_cli("beast", "xml", "--config", cfg, "--build-dir", layout.root, "--seed", 1)
    assert r.returncode == 2 and "--locus" in caplog.text
    caplog.clear()
    r = run_cli("beast", "xml", "--config", cfg, "--build-dir", layout.root, "--locus", "H")
    assert r.returncode == 2 and "--seed" in caplog.text


def test_xml_with_an_unreadable_config_is_a_usage_error(tmp_path, caplog):
    caplog.set_level(logging.ERROR, logger="wildphylo")
    r = run_cli("beast", "xml", "--aln", tmp_path / "a.fasta", "--config", tmp_path / "nope.yaml")
    assert r.returncode == 2
    assert "config not found" in caplog.text


def test_xml_without_aln_or_build_dir_is_a_usage_error(caplog):
    caplog.set_level(logging.ERROR, logger="wildphylo")
    assert run_cli("beast", "xml").returncode == 2
    assert "--aln is required" in caplog.text


def test_tip_missing_from_metadata_is_named_as_missing(aln, tmp_path):
    """A tip absent from the metadata is not a precision problem; the message
    must say which tips are missing, not blame their precision."""
    cfg = cfg_variant(tmp_path)
    meta = write_meta(tmp_path, uncertainty=0.0, precision="day")
    rows = meta.read_text().splitlines()
    meta.write_text("\n".join(r for r in rows if not r.startswith("ACC00009")) + "\n")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg, "--metadata", meta)
    assert r.returncode == 1
    assert "missing from" in r.stdout + r.stderr
    assert "not day-precision" not in r.stdout + r.stderr


# --- refusal details (review of the interval refusal) -----------------------


def write_table(tmp_path, text, name="raw.tsv"):
    p = tmp_path / name
    p.write_text(text)
    return p


def refuse(aln, tmp_path, *meta_args):
    """Run an interval config that must be refused; return (result, xml, traits)."""
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg_variant(tmp_path), *meta_args)
    return r, out, out.with_suffix(".traits.txt")


def refusal_scenarios(tmp_path):
    """name -> --metadata args, one per branch of the refusal."""
    sub = {}
    for n in ("zeros", "blanks", "missing"):
        sub[n] = tmp_path / n
        sub[n].mkdir()
    no_prec = write_table(
        tmp_path,
        "accession\tdate_uncertainty_years\n" + "".join(f"ACC{i:05d}\t0.0\n" for i in range(30)),
        "noprec.tsv",
    )
    return {
        "no metadata": (),
        "no uncertainty column": (
            "--metadata",
            write_meta(tmp_path, uncertainty=0, drop_column=True),
        ),
        "zeros on year tips": ("--metadata", write_meta(sub["zeros"], uncertainty=0.0)),
        "blanks on year tips": ("--metadata", write_meta(sub["blanks"], uncertainty="")),
        "no precision column": ("--metadata", no_prec),
        "tips missing": (
            "--metadata",
            write_table(
                sub["missing"],
                "accession\tdate_precision\tdate_uncertainty_years\nACC00001\tday\t0\n",
            ),
        ),
    }


SCENARIOS = [
    "no metadata",
    "no uncertainty column",
    "zeros on year tips",
    "blanks on year tips",
    "no precision column",
    "tips missing",
]


@pytest.mark.parametrize("name", SCENARIOS)
def test_refused_run_writes_no_file(aln, tmp_path, name):
    """A refused run must not leave a traits file behind with no XML to go with it."""
    r, out, traits = refuse(aln, tmp_path, *refusal_scenarios(tmp_path)[name])
    assert r.returncode == 1, r.stdout + r.stderr
    assert not out.exists()
    assert not traits.exists(), "the traits file was written before the refusal"
    assert list(tmp_path.glob("*.traits.txt")) == []


@pytest.mark.parametrize("name", SCENARIOS)
def test_refusal_names_the_real_fix_first_and_midpoint_last(aln, tmp_path, name):
    r, _, _ = refuse(aln, tmp_path, *refusal_scenarios(tmp_path)[name])
    text = " ".join((r.stdout + r.stderr).split())
    assert "Or set imprecise_date_policy to midpoint" in text
    assert text.count("midpoint") == 1
    assert text.rstrip().endswith("fixed dates."), text


def test_no_metadata_message_says_to_pass_metadata_first(aln, tmp_path):
    r, _, _ = refuse(aln, tmp_path)
    text = r.stdout + r.stderr
    assert text.index("--metadata") < text.index("midpoint")
    assert "Set imprecise_date_policy to midpoint" not in text


def test_metadata_without_accession_column_is_a_named_refusal(aln, tmp_path):
    meta = write_table(tmp_path, "id\tdate_uncertainty_years\nACC00001\t0.5\n")
    r, out, traits = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "Traceback" not in text
    assert str(meta) in text
    assert "accession" in text
    assert not out.exists()
    assert not traits.exists()


def test_empty_metadata_file_is_a_named_refusal(aln, tmp_path):
    meta = write_table(tmp_path, "")
    r, out, traits = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "Traceback" not in text
    assert str(meta) in text
    assert "empty" in text
    assert not out.exists()
    assert not traits.exists()


def test_duplicate_accession_rows_do_not_fake_a_precision_problem(aln, tmp_path):
    """Rows are not tips: a repeated accession on an all-day build still has
    nothing to sample, and must pass."""
    meta = write_meta(tmp_path, uncertainty=0.0, precision="day")
    meta.write_text(meta.read_text() + "ACC00003\tday\t0.0\nACC00004\tday\t0.0\n")
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg_variant(tmp_path), "--metadata", meta)
    assert r.returncode == 0, r.stdout + r.stderr
    assert out.exists()


def test_uncertainty_without_precision_column_names_the_missing_column(aln, tmp_path):
    meta = write_table(
        tmp_path,
        "accession\tdate_uncertainty_years\n" + "".join(f"ACC{i:05d}\t0.0\n" for i in range(30)),
    )
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "date_precision" in text
    assert str(meta) in text
    assert "not day-precision" not in text


def test_blank_and_zero_values_are_told_apart_and_tips_named(aln, tmp_path):
    def unc(i):
        return "" if i < 12 else "0.0"

    meta = write_meta(tmp_path, uncertainty=unc, precision="year")
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "12 tips have a blank" in text
    assert "18 tips have a zero" in text
    assert "ACC00000" in text
    # at most 10 named per group, with the count of the rest
    assert len(set(re.findall(r"ACC\d{5}", text))) == 20
    assert "and 2 more" in text
    assert "and 8 more" in text


def test_only_zeros_is_called_zeros_not_blanks(aln, tmp_path):
    meta = write_meta(tmp_path, uncertainty=0.0, precision="year")
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert "zero" in text
    assert "blank" not in text


def test_only_blanks_is_called_blanks_not_zeros(aln, tmp_path):
    meta = write_meta(tmp_path, uncertainty="", precision="year")
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert "blank" in text
    assert "zero" not in text


def mixed_meta(tmp_path, bad, *, day_tips=()):
    """Every tip has uncertainty 0.5 (year precision) except those in ``bad``,
    a dict of tip index -> uncertainty value written ("" is blank), and the
    ``day_tips`` indexes, which are day-precision with zero."""

    def unc(i):
        if i in day_tips:
            return 0.0
        return bad.get(i, 0.5)

    return write_meta(
        tmp_path, uncertainty=unc, precision=lambda i: "day" if i in day_tips else "year"
    )


def test_mixed_build_with_day_precise_tips_still_samples_the_rest(aln, tmp_path):
    """The normal build: day-precise tips have zero uncertainty, the others have
    some. Nothing is wrong, and the imprecise tips are sampled."""
    meta = mixed_meta(tmp_path, {}, day_tips=range(10))
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg_variant(tmp_path), "--metadata", meta)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "tipdate." in out.read_text()


def test_mixed_build_refuses_a_tip_missing_from_the_metadata(aln, tmp_path):
    meta = mixed_meta(tmp_path, {})
    meta.write_text("".join(ln for ln in meta.open() if not ln.startswith("ACC00009")))
    r, out, traits = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1, text
    assert "1 tips are missing from" in text
    assert "ACC00009" in text
    assert "blank" not in text
    assert "zero" not in text
    assert not out.exists()
    assert not traits.exists()


def test_mixed_build_refuses_a_tip_with_blank_uncertainty(aln, tmp_path):
    meta = mixed_meta(tmp_path, {3: ""})
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1, text
    assert "1 tips have a blank date_uncertainty_years" in text
    assert "ACC00003" in text
    assert "zero" not in text
    assert "missing" not in text


def test_mixed_build_refuses_a_year_tip_with_zero_uncertainty(aln, tmp_path):
    meta = mixed_meta(tmp_path, {5: 0.0, 6: 0.005})
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1, text
    assert "2 tips have a zero date_uncertainty_years" in text
    assert "ACC00005" in text
    assert "ACC00006" in text
    assert "blank" not in text


def test_mixed_build_passes_day_precise_tips_with_blank_uncertainty(aln, tmp_path):
    """A blank on a day-precise tip is harmless: the truth there is zero."""
    meta = mixed_meta(tmp_path, {}, day_tips=range(5))
    meta.write_text(meta.read_text().replace("day\t0.0", "day\t"))
    out = tmp_path / "i.xml"
    r = run(aln, out, "--config", cfg_variant(tmp_path), "--metadata", meta)
    assert r.returncode == 0, r.stdout + r.stderr


def test_mixed_build_without_precision_column_keeps_the_column_refusal(aln, tmp_path):
    meta = write_table(
        tmp_path,
        "accession\tdate_uncertainty_years\n"
        + "".join(f"ACC{i:05d}\t{0.0 if i == 2 else 0.5}\n" for i in range(30)),
    )
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "date_precision" in text


def test_more_than_ten_tips_in_a_group_are_cut_to_ten_with_the_count(aln, tmp_path):
    meta = mixed_meta(tmp_path, dict.fromkeys(range(15), 0.0))
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = r.stdout + r.stderr
    assert r.returncode == 1
    assert "15 tips have a zero" in text
    assert len(set(re.findall(r"ACC\d{5}", text))) == 10
    assert "and 5 more" in text


def test_mixed_refusal_names_the_fix_first_and_midpoint_last(aln, tmp_path):
    meta = mixed_meta(tmp_path, {3: "", 5: 0.0})
    r, _, _ = refuse(aln, tmp_path, "--metadata", meta)
    text = " ".join((r.stdout + r.stderr).split())
    assert "re-run" in text
    assert text.count("midpoint") == 1
    assert text.rstrip().endswith("fixed dates.")


def test_the_check_is_private():
    from wildphylo.stages import beast

    assert hasattr(beast, "_tip_uncertainty_problem")
    assert not hasattr(beast, "tip_uncertainty_problem")
