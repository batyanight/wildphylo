"""
Tests for the temporal-signal gate.

The point of these is that the gate must *fail* on data that cannot support a
clock. A gate that always passes is worse than no gate, because it launders
a guess into a result.
"""

import json
import random
from pathlib import Path

import pytest

from wildphylo import cli
from wildphylo import config as cfgmod
from wildphylo.layout import BuildLayout
from wildphylo.temporal import (
    assess,
    permutation_test,
    root_to_tip,
    sampling_diagnostics,
)


def clocklike(n=60, rate=8.5e-4, start=1990, span=30, noise=0.02, seed=1):
    rng = random.Random(seed)
    dates = [start + rng.random() * span for _ in range(n)]
    d0 = min(dates)
    dist = [(d - d0) * rate * (1 + rng.gauss(0, noise)) + 0.001 for d in dates]
    return dates, dist


def test_recovers_a_known_rate():
    """Sanity: on simulated clocklike data the slope must return the input rate."""
    dates, dist = clocklike(rate=8.5e-4)
    r = root_to_tip(dates, dist)
    assert r.slope == pytest.approx(8.5e-4, rel=0.10)
    assert r.r_squared > 0.95


def test_clocklike_data_passes():
    dates, dist = clocklike()
    rep = assess(dates, dist, n_perm=200)
    assert rep.verdict == "pass"


def test_random_distances_fail():
    """No clock signal must produce 'fail', not a confident bad answer."""
    rng = random.Random(7)
    dates = [1990 + rng.random() * 30 for _ in range(60)]
    dist = [rng.random() * 0.05 for _ in range(60)]
    rep = assess(dates, dist, n_perm=500)
    assert rep.verdict == "fail"


def test_inverted_time_axis_is_caught():
    """
    This repo's own history contains a run with the time axis reversed
    (date-backward vs date-forward) that survived 10^8 MCMC states. A negative
    root-to-tip slope is the cheapest possible detector for it.
    """
    dates, dist = clocklike()
    rep = assess(dates, list(reversed(dist)), n_perm=200)
    assert rep.verdict == "fail"
    assert any("non-positive" in n or "not distinguishable" in n for n in rep.notes)


def test_short_sampling_span_fails():
    dates, dist = clocklike(start=2020, span=1)
    rep = assess(dates, dist, n_perm=200, min_span=5.0)
    assert rep.verdict == "fail"
    assert any("span" in n for n in rep.notes)


def test_permutation_test_is_deterministic():
    dates, dist = clocklike()
    a = permutation_test(dates, dist, n_perm=200, seed=42)
    b = permutation_test(dates, dist, n_perm=200, seed=42)
    assert a == b


def test_permutation_p_is_small_for_real_signal():
    dates, dist = clocklike()
    assert permutation_test(dates, dist, n_perm=500) < 0.05


# --- sampling design diagnostics -------------------------------------------


def test_temporal_concentration_flagged():
    """
    The CDV dataset has 90% of tips in 2010-2019 but a TMRCA reported at 1976.
    The gate should say so out loud rather than leaving it to a footnote.
    """
    rng = random.Random(3)
    dates = [2010 + rng.random() * 9 for _ in range(90)] + [
        1992 + rng.random() * 15 for _ in range(10)
    ]
    d0 = min(dates)
    dist = [(d - d0) * 8.5e-4 + 0.001 for d in dates]
    rep = assess(dates, dist, n_perm=200)
    assert rep.concentration > 0.75
    assert any("10-year window" in n for n in rep.notes)
    assert rep.verdict in ("weak", "fail")


def test_year_only_dates_flagged():
    dates, dist = clocklike(n=100)
    precisions = ["year"] * 80 + ["day"] * 20
    rep = assess(dates, dist, precisions=precisions, n_perm=200)
    assert rep.frac_year_only == pytest.approx(0.8)
    assert any("year-only" in n for n in rep.notes)


def test_sparse_series_flagged():
    dates = [1990.5, 1991.5, 1992.5] + [2020 + i * 0.1 for i in range(30)]
    d0 = min(dates)
    dist = [(d - d0) * 8.5e-4 + 0.001 for d in dates]
    rep = assess(dates, dist, n_perm=200)
    assert rep.occupancy < 0.3
    assert any("sparse" in n or "gappy" in n for n in rep.notes)


def test_diagnostics_on_empty_input():
    assert sampling_diagnostics([]) == {}


def test_report_is_json_serialisable():
    import json

    dates, dist = clocklike()
    rep = assess(dates, dist, n_perm=100)
    json.dumps(rep.to_dict())


# --- time-scaled tree detection --------------------------------------------


def test_time_scaled_tree_recognised():
    """On a BEAST MCC tree branch lengths are years, so the slope must be +1."""
    rng = random.Random(11)
    dates = [1992 + rng.random() * 31 for _ in range(162)]
    root = 1976.0
    dist = [d - root for d in dates]  # exactly elapsed time
    rep = assess(dates, dist, n_perm=200)
    assert any("time-scaled tree" in n for n in rep.notes)


def test_inverted_time_scaled_tree_is_fatal():
    """
    The date-backward bug: tip heights run backwards. Slope is exactly -1.
    This must be caught and must be fatal, not a warning.
    """
    rng = random.Random(11)
    dates = [1992 + rng.random() * 31 for _ in range(162)]
    latest = max(dates)
    dist = [latest - d for d in dates]  # reversed axis
    rep = assess(dates, dist, n_perm=200)
    assert rep.verdict == "fail"
    assert any("TIME AXIS INVERTED" in n for n in rep.notes)


def test_a_failing_gate_still_writes_its_report(tmp_path):
    """
    REGRESSION. The gate exited 1 on a FAIL verdict, so Snakemake treated the
    rule as failed and deleted the report — the one artefact that matters most
    when the data turns out not to support tip-dating. Exit 0 by default; the
    workflow reads the verdict from the JSON.
    """
    import json

    # A tree whose branch lengths carry no relation to the dates in the labels.
    nwk = (
        "((A|x|2001.0:0.9,B|x|2002.0:0.1):0.5,(C|x|2003.0:0.8,D|x|2004.0:0.2):0.4,"
        "(E|x|2005.0:0.7,F|x|2006.0:0.3):0.6);"
    )
    tree = tmp_path / "t.nwk"
    tree.write_text(nwk)
    out = tmp_path / "r.json"
    rc = cli.main(
        ["gates", "temporal", "--tree", str(tree), "--permutations", "50", "--out-json", str(out)]
    )
    assert rc == 0, f"gate exited {rc}; report would be deleted"
    assert out.is_file(), "the report was not written"
    json.loads(out.read_text())


def test_exit_code_can_be_opted_into_for_shell_use(tmp_path):
    nwk = (
        "((A|x|2001.0:0.9,B|x|2002.0:0.1):0.5,(C|x|2003.0:0.8,D|x|2004.0:0.2):0.4,"
        "(E|x|2005.0:0.7,F|x|2006.0:0.3):0.6);"
    )
    tree = tmp_path / "t.nwk"
    tree.write_text(nwk)
    out = tmp_path / "r.json"
    rc = cli.main(
        [
            "gates",
            "temporal",
            "--tree",
            str(tree),
            "--permutations",
            "50",
            "--out-json",
            str(out),
            "--exit-nonzero-on-fail",
        ]
    )
    assert rc == 1
    assert out.is_file(), "the report must survive even when exiting non-zero"


# --- --build-dir ------------------------------------------------------------

CDV_CONFIG = Path(__file__).parent / "fixtures" / "configs" / "cdv.yaml"
SIX_TIPS = "((A:0.9,B:0.1):0.5,(C:0.8,D:0.2):0.4,(E:0.7,F:0.3):0.6);"


def _temporal_build(tmp_path):
    """A build directory holding what ``gates temporal`` reads: the ML tree and the metadata."""
    layout = BuildLayout.at(tmp_path / "cdv" / "20261101", cfgmod.load(CDV_CONFIG))
    layout.ml_tree("H").parent.mkdir(parents=True)
    layout.ml_tree("H").write_text(SIX_TIPS)
    layout.metadata().parent.mkdir(parents=True)
    rows = ["name\tdecimal_year"] + [f"{n}\t{2001 + i}.0" for i, n in enumerate("ABCDEF")]
    layout.metadata().write_text("\n".join(rows) + "\n")
    return layout


def test_build_dir_finds_inputs_and_writes_outputs_where_the_layout_says(tmp_path):
    layout = _temporal_build(tmp_path)
    argv = ["gates", "temporal", "--config", str(CDV_CONFIG)]
    rc = cli.main([*argv, "--build-dir", str(layout.root), "--locus", "H"])
    assert rc == 0
    assert layout.temporal_report("H").is_file()
    assert layout.temporal_report_md("H").is_file()
    assert layout.temporal_plot("H").is_file()


def test_build_dir_takes_thresholds_from_the_config(tmp_path):
    import json

    layout = _temporal_build(tmp_path)
    argv = ["gates", "temporal", "--config", str(CDV_CONFIG)]
    cli.main([*argv, "--build-dir", str(layout.root), "--locus", "H"])
    # cdv.yaml: permutations 1000, so the report records 1000 shuffles
    assert json.loads(layout.temporal_report("H").read_text())["permutation_n"] == 1000


def test_an_explicit_flag_beats_the_build_dir_default(tmp_path):
    layout = _temporal_build(tmp_path)
    elsewhere = tmp_path / "elsewhere.json"
    argv = ["gates", "temporal", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    rc = cli.main([*argv, "--locus", "H", "--out-json", str(elsewhere), "--permutations", "50"])
    assert rc == 0
    assert elsewhere.is_file()
    assert not layout.temporal_report("H").exists()


def test_build_dir_without_a_locus_or_config_is_a_usage_error(tmp_path):
    layout = _temporal_build(tmp_path)
    assert cli.main(["gates", "temporal", "--build-dir", str(layout.root), "--locus", "H"]) == 2
    argv = ["gates", "temporal", "--config", str(CDV_CONFIG), "--build-dir", str(layout.root)]
    assert cli.main(argv) == 2


def test_without_build_dir_the_tree_and_output_are_still_required(tmp_path):
    assert cli.main(["gates", "temporal", "--out-json", str(tmp_path / "r.json")]) == 2


def test_precision_joins_to_pipe_labelled_tips_when_strain_is_empty(tmp_path):
    """curate writes an empty `strain` and tips named ACCESSION|group|year (home#520)."""
    n = 20
    rows = ["accession\tstrain\thost_group\tdecimal_year\tdate_precision"]
    tips = []
    for i in range(n):
        acc = f"AY{100000 + i}"
        dec = 2000 + i + 0.5
        rows.append(f"{acc}.1\t\tdomestic_dog\t{dec:.3f}\tyear")
        tips.append(f"{acc}|domestic_dog|{dec:.3f}:{0.0005 * (i + 1):.6f}")
    meta = tmp_path / "meta.tsv"
    meta.write_text("\n".join(rows) + "\n")
    tree = tmp_path / "tree.nwk"
    tree.write_text("(" + ",".join(tips) + ");")
    out = tmp_path / "t.json"
    rc = cli.main(
        [
            *["gates", "temporal", "--tree", str(tree), "--metadata", str(meta)],
            *["--out-json", str(out), "--no-midpoint-root", "--permutations", "50"],
        ]
    )
    assert rc == 0
    doc = json.loads(out.read_text())
    assert doc["precision_counts"] == {"year": n}
    assert doc["frac_year_only"] == 1.0
    assert any("year-only" in note for note in doc["notes"])


def test_precision_joins_on_the_isolate_key_for_a_multi_locus_build(tmp_path):
    """With several loci curate labels tips by the strain or isolate, spaces made underscores."""
    rows = ["accession\tstrain\tisolate\thost_group\tdecimal_year\tdate_precision"]
    tips = []
    for i in range(6):
        dec = 2001 + i + 0.5
        rows.append(f"AB{i}.1\t\tstrain {i}\tdog\t{dec:.3f}\tmonth")
        tips.append(f"strain_{i}|dog|{dec:.3f}:{0.001 * (i + 1):.4f}")
    meta = tmp_path / "meta.tsv"
    meta.write_text("\n".join(rows) + "\n")
    tree = tmp_path / "tree.nwk"
    tree.write_text("(" + ",".join(tips) + ");")
    out = tmp_path / "t.json"
    cli.main(
        [
            *["gates", "temporal", "--tree", str(tree), "--metadata", str(meta)],
            *["--out-json", str(out), "--no-midpoint-root", "--permutations", "50"],
        ]
    )
    assert json.loads(out.read_text())["precision_counts"] == {"month": 6}


# --- the concentration threshold (wildphylo#15, home#586) --------------------


def _concentrated(k, n=100):
    """k tips in one 10-year window (2010 to 2019); the rest are far earlier and apart."""
    dates = [2010 + i * 0.09 for i in range(k)] + [1960 + j * 0.3 for j in range(n - k)]
    d0 = min(dates)
    return dates, [(d - d0) * 8.5e-4 + 0.001 for d in dates]


@pytest.mark.parametrize(
    ("k", "verdict", "flagged"),
    [(74, "pass", False), (75, "pass", False), (76, "weak", True)],
)
def test_concentration_threshold_is_exclusive_at_three_quarters(k, verdict, flagged):
    """Expected values were taken from the code before the constant was introduced."""
    dates, dist = _concentrated(k)
    rep = assess(dates, dist, n_perm=200)
    assert rep.concentration == pytest.approx(max(k, 100 - k) / 100)
    assert rep.verdict == verdict
    assert any("10-year window" in n for n in rep.notes) is flagged


@pytest.mark.parametrize(("limit", "weak"), [(0.5, True), (0.99, False)])
def test_note_and_verdict_use_one_threshold(monkeypatch, limit, weak):
    """Patching the constant moves the note and the verdict together."""
    from wildphylo import temporal

    monkeypatch.setattr(temporal, "_CONCENTRATION_WEAK_ABOVE", limit)
    dates, dist = _concentrated(60)  # concentration 0.60
    rep = assess(dates, dist, n_perm=200)
    assert (rep.verdict == "weak") is weak
    assert any("10-year window" in n for n in rep.notes) is weak
