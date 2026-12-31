"""
Branch support read from IQ-TREE's combined "SH-aLRT/UFboot" internal labels.

IQ-TREE writes both measures into one label when a config sets `tree.ufboot`
and `tree.alrt`. Bio.Phylo keeps such a label in `clade.name` and leaves
`clade.confidence` at None, so support was silently never read. The thresholds
in the configs are on the UFboot scale, so the UFboot value (the second one) is
the support used (DR-019). SH-aLRT is not thresholded.

The fixtures give every node an SH-aLRT that disagrees with its UFboot (99 where
the UFboot is weak, 10 where it is strong), so reading the wrong number of the
pair changes the answer.
"""

import io
import itertools
import re

from Bio import Phylo

from wildphylo.segments import _node_support, assess_congruence, splits
from wildphylo.stages.tree import clade_support

TAXA = set("ABCDEFGHIJKL")

# Two clades of three pairs each. Internal nodes in the order they close.
SHAPE = (
    "((((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):2,(((G:1,H:1):1,(I:1,J:1):1):1,(K:1,L:1):1):2);"
)
# One tip relocated (L and D swap places), so the shape differs from SHAPE.
MOVED = (
    "((((A:1,B:1):1,(C:1,L:1):1):1,(E:1,F:1):1):2,(((G:1,H:1):1,(I:1,J:1):1):1,(K:1,D:1):1):2);"
)

# UFboot for each internal node below the root, in closing order:
# AB, CD, ABCD, EF, ABCDEF | GH, IJ, GHIJ, KL, GHIJKL
UFBOOT = [95, 40, 90, 60, 88, 99, 10, 75, 70, 80]


def t(newick):
    return Phylo.read(io.StringIO(newick), "newick")


def label_internals(newick, ufboots, combined):
    """Put a label on every internal node except the root.

    combined=True writes "<aLRT>/<UFboot>" with an aLRT that contradicts the
    UFboot; combined=False writes the UFboot alone.
    """
    values = itertools.cycle(ufboots)

    def put(_match):
        u = next(values)
        if combined:
            alrt = 99 if u < 70 else 10
            return f"){alrt}/{u}"
        return f"){u}"

    return re.sub(r"\)(?=:)", put, newick)


def test_combined_labels_leave_confidence_unset_in_bio_phylo():
    """Documents the premise: the label lands in name, not confidence."""
    tree = t(label_internals(SHAPE, UFBOOT, combined=True))
    ab = tree.common_ancestor("A", "B")
    assert ab.confidence is None
    assert ab.name == "10/95"


def test_splits_drops_splits_whose_ufboot_is_below_the_threshold():
    """(i) The UFboot of a combined label is what collapse_support compares."""
    combined = t(label_internals(SHAPE, UFBOOT, combined=True))
    ufboot_only = t(label_internals(SHAPE, UFBOOT, combined=False))

    kept = splits(combined, TAXA, 70.0)

    assert kept == splits(ufboot_only, TAXA, 70.0)
    assert frozenset("AB") in kept  # UFboot 95 (its aLRT, 10, is below 70)
    assert frozenset("KL") in kept  # UFboot 70 is not below 70
    assert frozenset("CD") not in kept  # UFboot 40 (its aLRT, 99, is above 70)
    assert frozenset("IJ") not in kept  # UFboot 10
    assert frozenset("EF") not in kept  # UFboot 60
    assert len(kept) < len(splits(combined, TAXA, None))


def test_clade_support_returns_the_ufboot_value_not_none():
    """(ii) Stem is the UFboot of the clade's own label; inner is the minimum below it."""
    tree = t(label_internals(SHAPE, UFBOOT, combined=True))
    abcd = tree.common_ancestor("A", "D")

    stem, min_inner = clade_support(abcd)

    assert stem == 90.0
    assert min_inner == 40.0  # CD, the weakest of AB 95, CD 40, ABCD 90


def test_congruence_verdict_is_the_same_for_ufboot_only_and_combined_labels():
    """(iii) The same pair of trees gives the same verdict and max_rf either way."""
    only = assess_congruence(
        {
            "seg2": t(label_internals(SHAPE, UFBOOT, combined=False)),
            "seg6": t(label_internals(MOVED, UFBOOT, combined=False)),
        },
        collapse_support=70.0,
    )
    both = assess_congruence(
        {
            "seg2": t(label_internals(SHAPE, UFBOOT, combined=True)),
            "seg6": t(label_internals(MOVED, UFBOOT, combined=True)),
        },
        collapse_support=70.0,
    )

    assert both.verdict == only.verdict
    assert both.max_rf == only.max_rf
    assert both.pairwise_rf == only.pairwise_rf
    # Collapsing mattered here, so the comparison is not trivially equal.
    uncollapsed = assess_congruence(
        {
            "seg2": t(label_internals(SHAPE, UFBOOT, combined=True)),
            "seg6": t(label_internals(MOVED, UFBOOT, combined=True)),
        },
        collapse_support=None,
    )
    assert uncollapsed.max_rf != both.max_rf


# --- the note about ignored splits -----------------------------------------


def _ignored_notes(result):
    return [n for n in result.notes if "were ignored" in n]


def test_ignored_note_is_emitted_only_when_a_split_was_collapsed():
    weak = {
        "seg2": t(label_internals(SHAPE, UFBOOT, combined=True)),
        "seg6": t(label_internals(MOVED, UFBOOT, combined=True)),
    }
    strong = {
        "seg2": t(label_internals(SHAPE, [99], combined=True)),
        "seg6": t(label_internals(MOVED, [99], combined=True)),
    }
    bare = {"seg2": t(SHAPE), "seg6": t(MOVED)}

    assert len(_ignored_notes(assess_congruence(weak, collapse_support=70.0))) == 1
    assert "support below 70" in _ignored_notes(assess_congruence(weak, collapse_support=70.0))[0]
    # Threshold set, but nothing fell below it: nothing was ignored.
    assert _ignored_notes(assess_congruence(strong, collapse_support=70.0)) == []
    # Threshold set, tree carries no support: nothing was ignored.
    assert _ignored_notes(assess_congruence(bare, collapse_support=70.0)) == []
    # Collapsing off.
    assert _ignored_notes(assess_congruence(weak, collapse_support=None)) == []


# --- what must not change ---------------------------------------------------


def test_plain_numeric_labels_are_read_exactly_as_before():
    """A single-number label is Bio.Phylo's confidence; behaviour is unchanged."""
    tree = t(label_internals(SHAPE, UFBOOT, combined=False))
    assert tree.common_ancestor("A", "B").confidence == 95.0

    assert splits(tree, TAXA, 70.0) == {
        frozenset("AB"),
        frozenset("ABCD"),
        frozenset("ABCDEF"),
        frozenset("GH"),
        frozenset("GHIJ"),
        frozenset("KL"),
    }
    stem, min_inner = clade_support(tree.common_ancestor("A", "D"))
    assert (stem, min_inner) == (90.0, 40.0)


def test_labels_that_are_not_numbers_give_no_support_and_do_not_raise():
    """A real clade name, or a malformed pair, is not support: read nothing, as before."""
    named = SHAPE.replace("(A:1,B:1):1", "(A:1,B:1)Clade_X:1").replace(
        "(C:1,D:1):1", "(C:1,D:1)abc/def:1"
    )
    tree = t(named)

    assert clade_support(tree.common_ancestor("A", "B")) == (None, None)
    assert clade_support(tree.common_ancestor("C", "D")) == (None, None)
    assert splits(tree, TAXA, 70.0) == splits(t(SHAPE), TAXA, 70.0)


# --- tips and unreadable labels ---------------------------------------------


def test_a_tip_named_like_a_combined_label_is_not_support():
    """Only internal nodes carry support. A tip called "95/99" is a taxon name."""
    tree = t("((A:1,B:1):1,(C:1,95/99:1):1);")
    tip = next(tp for tp in tree.get_terminals() if tp.name == "95/99")

    assert _node_support(tip) is None
    assert clade_support(tip) == (None, None)


def _unreadable_notes(result):
    return [n for n in result.notes if "could not be read" in n]


def test_unreadable_support_labels_are_named_in_a_note_and_change_no_result():
    three = {
        "seg2": t(label_internals(SHAPE, UFBOOT, combined=True).replace("/", "/0.99/")),
        "seg6": t(MOVED),
    }
    r = assess_congruence(three, collapse_support=70.0)
    off = assess_congruence(three, collapse_support=None)

    notes = _unreadable_notes(r)
    assert len(notes) == 1
    assert "seg2" in notes[0] and "seg6" not in notes[0]
    assert _ignored_notes(r) == []
    # A note only: verdict and RF are what they are with collapsing off.
    assert (r.verdict, r.max_rf, r.pairwise_rf) == (off.verdict, off.max_rf, off.pairwise_rf)
    assert _unreadable_notes(off) == []


def test_clade_names_on_internal_nodes_are_unreadable_support_too():
    named = SHAPE.replace("(A:1,B:1):1", "(A:1,B:1)Clade_X:1")
    r = assess_congruence({"seg2": t(named), "seg6": t(MOVED)}, collapse_support=70.0)
    assert len(_unreadable_notes(r)) == 1


def test_a_tree_with_no_internal_labels_stays_silent_about_support():
    """No labels is a tree built without support, not an unreadable one."""
    r = assess_congruence({"seg2": t(SHAPE), "seg6": t(MOVED)}, collapse_support=70.0)
    assert _unreadable_notes(r) == []
