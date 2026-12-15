"""Record-level tests for the locus fallback and the vaccine filter.

These two functions decide which GenBank records enter a published analysis, so
each case is a record shaped like real GenBank data: the cases the findings
(home#330, home#333) name, and near misses that must keep working.
"""

import pytest

pytest.importorskip("Bio")

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from wildphylo.stages.curate import extract_locus, extract_source_fields, is_vaccine

H_LOCUS = {
    "aliases": ["H", "HA", "hemagglutinin", "haemagglutinin", "H protein", "HA gene"],
    "expected_length": 1824,
    "length_tolerance": 0.15,
    "min_usable_length": 400,
}

CDV_PATTERNS = [
    "onderstepoort",
    "cdv3",
    "cdv-3",
    "vaccine",
    "vaccinal",
    "attenuated",
    "galaxy",
    "quantum",
    "vanguard",
    "continuum",
    "from cdna",
]


def make_record(description, n=900, source=None, organism="Canine distemper virus"):
    """An unannotated record (no CDS features) with a source feature."""
    rec = SeqRecord(Seq("A" * n), id="XX000001.1", description=description)
    rec.annotations["organism"] = organism
    quals = {"organism": [organism]}
    for key, val in (source or {}).items():
        quals[key] = [val]
    rec.features.append(SeqFeature(FeatureLocation(0, n), type="source", qualifiers=quals))
    return rec


# --- home#330: the description fallback matched aliases as substrings ---------


@pytest.mark.parametrize(
    "description",
    [
        "Canine distemper virus isolate Shanghai/2014 phosphoprotein (P) gene, partial cds",
        "Canine distemper virus strain China/2011 nucleocapsid protein (N) gene, partial cds",
        "Canine distemper virus isolate CDV/host-1 polymerase (L) gene, partial cds",
        "Shanghai phosphoprotein",
        "Canine distemper virus isolate Hanoi/2019 matrix protein (M) gene, partial cds",
    ],
)
def test_locus_fallback_ignores_alias_inside_other_words(description):
    seq, how = extract_locus(make_record(description, n=900), H_LOCUS, {})
    assert (seq, how) == ("", "")


@pytest.mark.parametrize(
    ("description", "n", "how_expected"),
    [
        (
            "Canine distemper virus isolate X/2014 H gene, partial cds",
            900,
            "length_heuristic_partial",
        ),
        (
            "Canine distemper virus isolate X/2014 hemagglutinin (H) gene, complete cds",
            1824,
            "length_heuristic_full",
        ),
        (
            "Canine distemper virus strain X haemagglutinin gene, partial cds",
            900,
            "length_heuristic_partial",
        ),
        (
            "Canine distemper virus isolate X/2014 HA protein gene, partial cds",
            900,
            "length_heuristic_partial",
        ),
        (
            "Canine distemper virus isolate X/2014 H protein (H) mRNA, partial cds",
            900,
            "length_heuristic_partial",
        ),
        (
            "Canine distemper virus hemagglutinin-neuraminidase gene",
            900,
            "length_heuristic_partial",
        ),
    ],
)
def test_locus_fallback_keeps_whole_word_alias(description, n, how_expected):
    seq, how = extract_locus(make_record(description, n=n), H_LOCUS, {})
    assert how == how_expected
    assert len(seq) == n


def test_locus_fallback_alias_is_case_insensitive():
    rec = make_record("Canine distemper virus isolate X/2014 HEMAGGLUTININ gene", n=900)
    assert extract_locus(rec, H_LOCUS, {})[1] == "length_heuristic_partial"


def test_locus_fallback_alias_with_regex_characters_is_literal():
    locus = {**H_LOCUS, "aliases": ["H.A", "S(2)"]}
    assert extract_locus(make_record("isolate HxA gene", 900), locus, {}) == ("", "")
    assert extract_locus(make_record("isolate H.A gene", 900), locus, {})[1] != ""
    assert extract_locus(make_record("isolate S(2) gene", 900), locus, {})[1] != ""


# --- home#333: the vaccine filter never read /note, and matched substrings ----


def test_vaccine_named_only_in_source_note_is_excluded():
    rec = make_record(
        "Canine distemper virus isolate field-2019 H gene, partial cds",
        source={"strain": "field-2019", "note": "vaccine-derived, Onderstepoort-like"},
    )
    meta = extract_source_fields(rec)
    flag, pat = is_vaccine(rec, meta, CDV_PATTERNS)
    assert flag is True
    assert pat in {"onderstepoort", "vaccine"}


def test_vaccine_named_only_in_cds_note_is_excluded():
    rec = make_record("Canine distemper virus isolate field-2019 H gene, partial cds")
    rec.features.append(
        SeqFeature(
            FeatureLocation(0, 600),
            type="CDS",
            qualifiers={"gene": ["H"], "note": ["attenuated vaccine lineage"]},
        )
    )
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS)[0] is True


def test_field_isolate_with_cdv37_name_is_kept():
    rec = make_record(
        "Canine distemper virus isolate CDV37/2015 H gene, partial cds",
        source={"strain": "CDV37/2015", "isolate": "CDV37/2015"},
    )
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS) == (False, "")


@pytest.mark.parametrize(
    "description",
    [
        "Canine distemper virus isolate Quantumville/2016 H gene",
        "Canine distemper virus isolate Galaxyx-12 H gene",
        "Canine distemper virus isolate Vanguards/2018 H gene",
        "Canine distemper virus isolate Continuums-1 H gene",
        "Canine distemper virus isolate unattenuated-like/2017 H gene",
    ],
)
def test_pattern_inside_a_longer_word_is_not_a_match(description):
    rec = make_record(description)
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS) == (False, "")


@pytest.mark.parametrize(
    ("description", "strain", "expected_pattern"),
    [
        ("Canine distemper virus strain Onderstepoort H gene", "Onderstepoort", "onderstepoort"),
        ("Canine distemper virus vaccine strain H gene", "", "vaccine"),
        ("Canine distemper virus isolate CDV3 H gene", "CDV3", "cdv3"),
        ("Canine distemper virus isolate CDV-3 H gene", "CDV-3", "cdv-3"),
        ("Canine distemper virus clone rescued from cDNA H gene", "", "from cdna"),
        ("Canine distemper virus vaccine-derived isolate H gene", "", "vaccine"),
    ],
)
def test_real_vaccine_records_are_still_flagged(description, strain, expected_pattern):
    rec = make_record(description, source={"strain": strain} if strain else None)
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS) == (True, expected_pattern)


def test_pattern_with_regex_characters_is_literal():
    rec = make_record("Canine distemper virus isolate X H gene", source={"note": "a+b"})
    assert is_vaccine(rec, extract_source_fields(rec), ["a.b", "a+b"]) == (True, "a+b")
    assert is_vaccine(rec, extract_source_fields(rec), ["a.b"]) == (False, "")


def test_empty_pattern_never_matches():
    rec = make_record("Canine distemper virus isolate X H gene")
    assert is_vaccine(rec, extract_source_fields(rec), [""]) == (False, "")


def test_pattern_touching_a_digit_is_not_a_match():
    # Documents the whole-word rule: a product name with a digit stuck to it is kept.
    rec = make_record("Canine distemper virus isolate Quantum2 H gene")
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS) == (False, "")


def test_pattern_touching_a_non_ascii_letter_is_not_a_match():
    rec = make_record("Canine distemper virus isolate équantum/2016 H gene")
    assert is_vaccine(rec, extract_source_fields(rec), CDV_PATTERNS) == (False, "")
