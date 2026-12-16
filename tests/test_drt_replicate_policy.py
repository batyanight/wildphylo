"""Date-randomisation replicates must use the same date policy as the real chain (#13)."""

from __future__ import annotations

import random
import xml.etree.ElementTree as ET

from wildphylo.stages.beast import _randomised_xml


def _inputs():
    rng = random.Random(1)
    seqs = {
        f"A{i}|h|{2000 + i}.5": "".join(rng.choice("ACGT") for _ in range(40)) for i in range(8)
    }
    info = {k: (k.split("|")[0], "h", 2000 + i + 0.5) for i, k in enumerate(seqs)}
    years = [info[k][2] for k in seqs]
    # tips 0-3 are year-only (window 0.5); tips 4-7 are precise (no entry)
    unc = {k: 0.5 for i, k in enumerate(seqs) if i < 4}
    settings = {
        "rate": 1e-3,
        "chain": 1000,
        "log_every": 100,
        "prefix": "t",
        "tree_prior": "coalescent_constant",
        "clock_model": "relaxed_lognormal",
        "rate_note": "",
    }
    return seqs, info, years, unc, settings


def test_interval_policy_reaches_the_replicate():
    seqs, info, years, unc, settings = _inputs()
    interval = {**settings, "date_policy": "interval", "uncertainties": unc}
    xml = _randomised_xml(seqs, info, years, random.Random(3), 1, interval, "note")
    ET.fromstring(xml)
    assert xml.count("MRCAPrior") >= len(unc)  # one bounded prior per imprecise tip


def test_midpoint_replicate_has_no_tip_date_priors():
    seqs, info, years, _, settings = _inputs()
    xml = _randomised_xml(seqs, info, years, random.Random(3), 1, settings, "note")
    assert "MRCAPrior" not in xml


def test_windows_travel_with_their_dates_so_the_imprecise_count_is_kept():
    seqs, info, years, unc, settings = _inputs()
    interval = {**settings, "date_policy": "interval", "uncertainties": unc}
    plain = _randomised_xml(seqs, info, years, random.Random(9), 2, interval, "note")
    other = _randomised_xml(seqs, info, years, random.Random(10), 2, interval, "note")
    assert plain.count("MRCAPrior") == other.count("MRCAPrior")
