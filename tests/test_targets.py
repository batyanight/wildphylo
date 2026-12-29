"""
Which targets `rule all` asks for once the temporal-signal gate has resolved
(home#535, wildphylo#12 fault 2).

The comparison gate is requested only when every locus passed: its rule takes
the Auspice dataset of EVERY locus as input, so requesting it with a blocked
locus would build the dataset `on_fail: stop` exists to withhold.
"""

from pathlib import Path
from typing import Any

from wildphylo.layout import BuildLayout
from wildphylo.targets import blocked_warning, select_targets

LAYOUT = BuildLayout(Path("builds/x/20260101"), "x", None)


def _cfg(on_fail: str | None = None, **extra: Any) -> dict[str, Any]:
    cfg: dict[str, Any] = {"nextstrain": {"build_name": "x"}, "beast": {}}
    if on_fail is not None:
        cfg["temporal_signal"] = {"on_fail": on_fail}
    cfg.update(extra)
    return cfg


def _names(paths: list[str]) -> set[str]:
    return {Path(p).name for p in paths}


COMPARE = str(LAYOUT.build_comparison())


def test_all_loci_pass_multi_locus_withholds_comparison_with_a_note() -> None:
    # gates compare exits 2 without --locus, so a requested comparison would
    # fail the end of every multi-locus run (home#535). Update with the fix.
    sel = select_targets({"a": "pass", "b": "pass"}, _cfg(), LAYOUT)
    assert COMPARE not in sel.targets
    assert sel.note
    assert sel.blocked == []
    assert str(LAYOUT.auspice_dataset("x", "a")) in sel.targets
    assert str(LAYOUT.auspice_dataset("x", "b")) in sel.targets


def test_one_locus_fails_on_fail_stop_withholds_comparison_and_dataset() -> None:
    sel = select_targets({"a": "pass", "b": "fail"}, _cfg("stop"), LAYOUT)
    assert sel.blocked == ["b"]
    assert COMPARE not in sel.targets
    assert str(LAYOUT.auspice_dataset("x", "b")) not in sel.targets
    assert str(LAYOUT.auspice_dataset("x", "a")) in sel.targets


def test_default_on_fail_is_stop() -> None:
    sel = select_targets({"a": "pass", "b": "fail"}, _cfg(), LAYOUT)
    assert sel.blocked == ["b"]
    assert COMPARE not in sel.targets


def test_one_locus_fails_on_fail_warn_passes_everything_through() -> None:
    sel = select_targets({"a": "pass", "b": "fail"}, _cfg("warn"), LAYOUT)
    assert sel.blocked == []
    assert COMPARE not in sel.targets  # multi-locus, see above
    assert str(LAYOUT.auspice_dataset("x", "b")) in sel.targets


def test_every_locus_fails_on_fail_stop_requests_nothing() -> None:
    sel = select_targets({"a": "fail", "b": "fail"}, _cfg("stop"), LAYOUT)
    assert sel.targets == []
    assert sel.blocked == ["a", "b"]


def test_single_locus_pass_requests_comparison_and_bare_dataset() -> None:
    sel = select_targets({"a": "pass"}, _cfg(), LAYOUT)
    assert sel.note is None
    assert COMPARE in sel.targets
    assert str(LAYOUT.auspice_dataset("x")) in sel.targets


def test_single_locus_fail_stop_requests_nothing() -> None:
    sel = select_targets({"a": "fail"}, _cfg("stop"), LAYOUT)
    assert sel.targets == []
    assert COMPARE not in sel.targets


def test_single_locus_fail_warn_requests_comparison() -> None:
    sel = select_targets({"a": "fail"}, _cfg("warn"), LAYOUT)
    assert COMPARE in sel.targets
    assert str(LAYOUT.auspice_dataset("x")) in sel.targets


def test_optional_reports_follow_config() -> None:
    cfg = _cfg(beast={"date_randomisation": {"enabled": True}})
    sel = select_targets({"a": "pass"}, cfg, BuildLayout(LAYOUT.root, "x", None))
    assert "drt_summary.json" in _names(sel.targets)
    assert str(LAYOUT.convergence_report("a")) in sel.targets


def test_warning_names_blocked_loci_and_the_skipped_comparison() -> None:
    msg = blocked_warning(["b"])
    assert "b" in msg
    assert "on_fail: warn" in msg
    assert "comparison" in msg.lower()
