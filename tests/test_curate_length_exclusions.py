"""Per-locus length exclusions apply to multi-locus configs too (home#519).

`_curate` used to wrap the `<locus>_shorter_than_<n>nt` and
`<locus>_length_implausible_check_annotation` exclusions in `len(loci) == 1`,
so for every segmented pathogen `min_usable_length` and `expected_length` were
dead keys and a 300 nt fragment was aligned as a full taxon.
"""

from __future__ import annotations

import argparse
import copy
import random
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from wildphylo.config import load
from wildphylo.stages.curate import _curate

ROOT = Path(__file__).resolve().parents[1]
SEG2 = {
    "name": "seg2",
    "segment": 2,
    "aliases": ["VP2", "segment 2"],
    "expected_length": 2926,
    "min_usable_length": 600,
    "analyse": True,
}
SEG6 = {
    "name": "seg6",
    "segment": 6,
    "aliases": ["VP5", "segment 6"],
    "expected_length": 1638,
    "min_usable_length": 500,
    "analyse": True,
}


def _rec(acc, length, gene, span, segment, isolate, host, date, extra_cds=()):
    rng = random.Random(acc)
    seq = "".join(rng.choice("ACGT") for _ in range(length))
    r = SeqRecord(
        Seq(seq), id=acc, name=acc.split(".")[0], description=f"Bluetongue virus {isolate} {gene}"
    )
    r.annotations["molecule_type"] = "ss-RNA"
    r.annotations["organism"] = "Bluetongue virus"
    src = SeqFeature(SimpleLocation(0, length), type="source")
    src.qualifiers = {
        "organism": ["Bluetongue virus"],
        "host": [host],
        "collection_date": [date],
        "isolate": [isolate],
        "geo_loc_name": ["Italy: Sardinia"],
    }
    if segment:
        src.qualifiers["segment"] = [segment]
    r.features.append(src)
    for g, (a, b) in [(gene, span), *extra_cds]:
        cds = SeqFeature(SimpleLocation(a, b), type="CDS")
        cds.qualifiers = {"gene": [g], "product": [g]}
        r.features.append(cds)
    return r


def _cfg(loci):
    cfg = copy.deepcopy(load(ROOT / "config" / "pathogen" / "btv.yaml"))
    cfg["loci"] = [dict(x) for x in loci]
    cfg.pop("locus", None)
    if len(loci) == 1:
        cfg["locus"] = cfg.pop("loci")[0]
        cfg.pop("segments", None)
    return cfg


def _run(cfg, records, tmp_path):
    gb = tmp_path / "in.gb"
    SeqIO.write(records, gb, "genbank")
    out = tmp_path / "out"
    rc = _curate(argparse.Namespace(keep_vaccines=False, accept_unreviewed=True), cfg, gb, out)
    assert rc == 0
    return out


def _records():
    return [
        # seg2 annotated as 300 nt, below min_usable_length 600
        _rec("MZ000001.1", 320, "VP2", (10, 310), "2", "ISO1", "Ovis aries", "2015-06-01"),
        _rec("MZ000002.1", 1700, "VP5", (20, 1658), "6", "ISO1", "Ovis aries", "2015-06-01"),
        _rec("MZ000003.1", 2960, "VP2", (10, 2936), "2", "ISO2", "Bos taurus", "2016-07-11"),
        _rec("MZ000004.1", 1700, "VP5", (20, 1658), "6", "ISO2", "Bos taurus", "2016-07-11"),
    ]


@pytest.fixture(autouse=True)
def _from_repo_root(monkeypatch):
    monkeypatch.chdir(ROOT)


def _fasta_ids(path):
    return [r.id for r in SeqIO.parse(str(path), "fasta")]


def _reasons(out):
    ex = pd.read_csv(out / "exclusions.tsv", sep="\t")
    return dict(zip(ex["accession"], ex["exclude_reason"], strict=True))


def test_multilocus_short_annotation_is_excluded_and_not_in_fasta(tmp_path):
    out = _run(_cfg([SEG2, SEG6]), _records(), tmp_path)
    assert _reasons(out)["MZ000001.1"] == "seg2_shorter_than_600nt"
    ids = _fasta_ids(out / "seg2.fasta")
    assert len(ids) == 1
    assert ids[0].startswith("ISO2|")
    assert "MZ000001.1" not in set(pd.read_csv(out / "metadata_clean.tsv", sep="\t")["accession"])


def test_single_locus_form_gives_the_same_exclusion(tmp_path):
    recs = [r for r in _records() if "VP2" in r.description]
    out = _run(_cfg([SEG2]), recs, tmp_path)
    assert _reasons(out) == {"MZ000001.1": "seg2_shorter_than_600nt"}


def test_multilocus_implausibly_long_annotation_is_excluded(tmp_path):
    # 4000 nt against expected 2926 (cap 1.15x = 3365)
    recs = _records()
    recs[2] = _rec("MZ000003.1", 4100, "VP2", (10, 4010), "2", "ISO2", "Bos taurus", "2016-07-11")
    out = _run(_cfg([SEG2, SEG6]), recs, tmp_path)
    assert _reasons(out)["MZ000003.1"] == "seg2_length_implausible_check_annotation"
    assert not any(i.startswith("ISO2|") for i in _fasta_ids(out / "seg2.fasta"))


def test_record_with_one_short_and_one_good_locus_keeps_the_good_one(tmp_path):
    # One record carries both genes: seg2 too short, seg6 fine. The record
    # stays (it is usable for seg6) but the short seg2 sequence must not reach
    # seg2.fasta.
    both = _rec(
        "MZ000009.1",
        2000,
        "VP2",
        (10, 310),
        "",
        "ISO9",
        "Ovis aries",
        "2017-01-01",
        extra_cds=[("VP5", (400, 2038))],
    )
    out = _run(_cfg([SEG2, SEG6]), [*_records(), both], tmp_path)
    assert "MZ000009.1" not in _reasons(out)
    assert not any(i.startswith("ISO9|") for i in _fasta_ids(out / "seg2.fasta"))
    assert any(i.startswith("ISO9|") for i in _fasta_ids(out / "seg6.fasta"))
