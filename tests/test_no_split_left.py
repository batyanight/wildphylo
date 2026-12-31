"""
A pair of segment trees with no split left after collapsing was not compared.

Before DR-024 such a pair got RF 0.0, which is under `congruent_max_rf`, so
two weakly supported trees read `congruent`. Nothing had been compared
(batyanight/home#581).
"""

import io
import json
from pathlib import Path

from Bio import Phylo

from wildphylo import cli
from wildphylo.segments import assess_congruence, normalised_rf

# Two six-tip trees with opposite topologies. Every split has support 10.
WEAK_A = "((((A,B)10,C)10,D)10,(E,F)10);"
WEAK_B = "((((A,E)10,C)10,F)10,(B,D)10);"
# The same six tips with every split at 95: nothing is collapsed at 70.
STRONG_A = "((((A,B)95,C)95,D)95,(E,F)95);"
# One tree keeps splits (95) and the other keeps none (10), same topology.
STRONG_B = "((((A,E)95,C)95,F)95,(B,D)95);"


def t(newick):
    return Phylo.read(io.StringIO(newick), "newick")


def _pair(x, y, **kw):
    return assess_congruence({"seg2": t(x), "seg6": t(y)}, **kw)


# --- the pair that was not compared -----------------------------------------


def test_pair_with_no_split_left_is_unknown_and_named():
    r = _pair(WEAK_A, WEAK_B, collapse_support=70.0)
    assert r.verdict == "unknown"
    assert r.concatenate is False
    # The Done-when's literal assertion; the line above implies it.
    assert r.verdict != "congruent"
    note = next(n for n in r.notes if "no split was left to compare" in n)
    assert "seg2" in note and "seg6" in note and "70" in note
    assert "says nothing about congruence" in note
    assert not any("concatenation is defensible" in n for n in r.notes)


def test_segment_name_with_a_pipe_does_not_break_the_note():
    star = "(A,B,C,D,E,F);"
    r = assess_congruence({"seg|a": t(star), "seg2": t(star)}, collapse_support=70.0)
    assert r.verdict == "unknown"
    note = next(n for n in r.notes if "not compared" in n)
    assert "seg|a" in note and "seg2" in note


def test_note_without_a_threshold_says_neither_tree_has_a_resolved_split():
    star = "(A,B,C,D,E,F);"
    r = assess_congruence({"seg2": t(star), "seg6": t(star)}, collapse_support=None)
    assert r.verdict == "unknown"
    assert (
        "segments seg2 and seg6 were not compared: neither tree has a resolved split, "
        "so the pair says nothing about congruence"
    ) in r.notes


def test_pair_with_no_split_left_shows_no_distance():
    r = _pair(WEAK_A, WEAK_B, collapse_support=70.0)
    assert "seg2|seg6" not in r.pairwise_rf
    assert r.max_rf is None
    assert r.mean_rf is None
    json.dumps(r.to_dict())  # still serialises


def test_same_pair_without_collapsing_is_still_decoupled():
    r = _pair(WEAK_A, WEAK_B, collapse_support=None)
    assert r.verdict == "decoupled"
    assert r.max_rf == 1.0


def test_one_tree_keeps_splits_and_the_other_none_is_still_rf_one():
    r = _pair(STRONG_A, WEAK_B, collapse_support=70.0)
    assert r.pairwise_rf == {"seg2|seg6": 1.0}
    assert r.max_rf == 1.0
    assert r.verdict == "decoupled"


def test_normalised_rf_signature_and_value_unchanged():
    taxa = set("ABCDEF")
    assert normalised_rf(t(WEAK_A), t(WEAK_B), taxa, 70.0) == 0.0
    assert normalised_rf(t(WEAK_A), t(WEAK_B), taxa) == 1.0


# --- pairs with a split left in each tree: same as on main ------------------


def test_congruent_pair_unchanged(topologies):
    r = _pair(topologies["congruent"], topologies["congruent"], collapse_support=None)
    assert (r.verdict, r.max_rf, r.mean_rf, r.concatenate) == ("congruent", 0.0, 0.0, True)
    assert r.pairwise_rf == {"seg2|seg6": 0.0}


def test_mixed_pair_unchanged(topologies):
    r = _pair(
        topologies["congruent"],
        topologies["one_moved"],
        collapse_support=None,
        decoupled_min_rf=0.6,
    )
    assert (r.verdict, r.max_rf, r.concatenate) == ("mixed", 0.4444, False)
    assert r.pairwise_rf == {"seg2|seg6": 0.4444}


def test_decoupled_pair_unchanged(topologies):
    r = _pair(topologies["congruent"], topologies["swapped"], collapse_support=None)
    assert (r.verdict, r.max_rf, r.concatenate) == ("decoupled", 1.0, False)
    assert r.pairwise_rf == {"seg2|seg6": 1.0}


def test_strong_pair_with_collapsing_on_is_still_compared():
    r = _pair(STRONG_A, STRONG_B, collapse_support=70.0)
    assert r.verdict == "decoupled"
    assert r.max_rf == 1.0


# --- more than two segments (the reading taken in DR-024) -------------------


def _three(**kw):
    return assess_congruence(
        {"seg1": t(STRONG_A), "seg2": t(WEAK_A), "seg3": t(WEAK_B)},
        collapse_support=70.0,
        **kw,
    )


def test_three_segments_no_pair_compared_is_unknown():
    r = assess_congruence(
        {"seg1": t(WEAK_A), "seg2": t(WEAK_B), "seg3": t(WEAK_A)}, collapse_support=70.0
    )
    assert r.verdict == "unknown" and r.concatenate is False
    assert r.pairwise_rf == {} and r.max_rf is None
    assert sum("no split was left to compare" in n for n in r.notes) == 3


def test_three_segments_decoupled_compared_pairs_stand_and_note_the_gap():
    r = _three()
    assert r.verdict == "decoupled" and r.concatenate is False
    assert sorted(r.pairwise_rf) == ["seg1|seg2", "seg1|seg3"]
    assert r.max_rf == 1.0
    gap = [n for n in r.notes if "no split was left to compare" in n]
    assert len(gap) == 1 and "seg2" in gap[0] and "seg3" in gap[0]


def test_three_segments_mixed_compared_pairs_stand():
    r = _three(decoupled_min_rf=1.5)
    assert r.verdict == "mixed" and r.concatenate is False
    assert any("no split was left to compare" in n for n in r.notes)


def test_three_segments_congruent_compared_pairs_become_unknown():
    # An absurd congruent_max_rf makes the compared pairs alone read congruent.
    r = _three(congruent_max_rf=1.0)
    assert r.verdict == "unknown" and r.concatenate is False
    assert not any("concatenation is defensible" in n for n in r.notes)
    assert any("no split was left to compare" in n for n in r.notes)


# --- the reader --------------------------------------------------------------


def test_congruence_gate_report_does_not_crash_on_a_pair_with_no_value(tmp_path: Path):
    paths = []
    for name, nwk in (("seg2", WEAK_A), ("seg6", WEAK_B)):
        p = tmp_path / f"{name}.nwk"
        p.write_text(nwk)
        paths.append(str(p))
    out = tmp_path / "congruence.json"
    md = tmp_path / "congruence.md"
    rc = cli.main(
        [
            "gates",
            "congruence",
            "--trees",
            *paths,
            "--out-json",
            str(out),
            "--out-md",
            str(md),
        ]
    )
    # Without --require-concatenation the gate exits 0 whatever the verdict.
    assert rc == 0
    data = json.loads(out.read_text())
    assert data["verdict"] == "unknown"
    assert data["max_rf"] is None and data["pairwise_rf"] == {}
    text = md.read_text()
    assert "UNKNOWN" in text
    assert "not compared" in text
    assert "0.0000" not in text


# --- the two older results that compare nothing (home#585) -------------------


def test_single_segment_result_has_no_rf_values(topologies):
    r = assess_congruence({"seg2": t(topologies["congruent"])})
    assert (r.verdict, r.concatenate) == ("congruent", True)
    assert r.mean_rf is None and r.max_rf is None
    assert r.pairwise_rf == {}
    assert any("vacuous" in n for n in r.notes)


def test_fewer_than_four_shared_taxa_result_has_no_rf_values():
    a = t("((A:1,B:1):1,(C:1,D:1):1);")
    b = t("((W:1,X:1):1,(Y:1,Z:1):1);")
    r = assess_congruence({"seg2": a, "seg6": b}, collapse_support=None)
    assert (r.verdict, r.concatenate) == ("unknown", False)
    assert r.mean_rf is None and r.max_rf is None
    assert r.pairwise_rf == {}


def test_gate_report_says_not_compared_for_fewer_than_four_shared_taxa(tmp_path: Path):
    paths = []
    for name, nwk in (("seg2", "((A,B),(C,D));"), ("seg6", "((W,X),(Y,Z));")):
        p = tmp_path / f"{name}.nwk"
        p.write_text(nwk)
        paths.append(str(p))
    out = tmp_path / "congruence.json"
    md = tmp_path / "congruence.md"
    rc = cli.main(
        ["gates", "congruence", "--trees", *paths, "--out-json", str(out), "--out-md", str(md)]
    )
    assert rc == 0
    data = json.loads(out.read_text())
    assert data["verdict"] == "unknown" and data["concatenate"] is False
    assert data["max_rf"] is None and data["mean_rf"] is None
    text = md.read_text()
    assert text.count("not compared") == 2
    assert "0.0000" not in text
