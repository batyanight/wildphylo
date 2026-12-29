"""Which targets ``rule all`` requests once the temporal-signal gate has resolved.

The Snakefile reads the per-locus verdicts from the gate reports (it has to,
the checkpoint is Snakemake's) and hands them to :func:`select_targets`, which
holds the decision so it can be tested without a DAG.

The build comparison is requested only when every locus passed. Its rule
(``publish``) takes the Auspice dataset of every locus as input, so asking for
it with a blocked locus would build the dataset that ``on_fail: stop`` exists
to withhold (home#535). It is also requested only for a single-locus config,
because ``gates compare`` cannot yet pick a dataset for several loci.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from wildphylo.layout import BuildLayout


MULTI_LOCUS_NOTE = (
    "The build comparison is not requested for a multi-locus config: "
    "`wildphylo gates compare` needs --locus to find a dataset and exits 2 "
    "without it (home#535). Compare by hand with `gates compare --locus L`."
)


@dataclass(frozen=True)
class TargetSelection:
    targets: list[str]
    """Paths to request, as strings; empty when every locus is blocked."""
    blocked: list[str]
    """Loci whose Bayesian and Nextstrain steps are withheld, in config order."""
    note: str | None = None
    """A log line when the comparison is withheld for a reason other than a blocked locus."""


def select_targets(
    verdicts: dict[str, str], cfg: dict[str, Any], layout: BuildLayout
) -> TargetSelection:
    """Targets for the loci in ``verdicts`` (locus -> temporal verdict, config order).

    A locus is blocked when its verdict is ``fail`` and
    ``temporal_signal.on_fail`` is ``stop`` (the default). Dataset, convergence
    and the optional trait-signal and date-randomisation reports are requested
    for the passing loci. The build comparison is added only when no locus is
    blocked and the config has a single locus (``note`` says why otherwise).
    """
    loci = list(verdicts)
    on_fail = (cfg.get("temporal_signal") or {}).get("on_fail", "stop")
    passing = [x for x in loci if not (verdicts[x] == "fail" and on_fail == "stop")]
    blocked = [x for x in loci if x not in passing]
    if not passing:
        return TargetSelection([], blocked)

    build = cfg["nextstrain"]["build_name"]
    beast = cfg.get("beast") or {}
    dta = beast.get("discrete_trait") or {}
    trait_signal = bool(dta.get("enabled")) and dta.get("signal_gate", True)

    targets: list[str] = []
    if len(loci) > 1:
        targets += [str(layout.auspice_dataset(build, x)) for x in passing]
    else:
        targets.append(str(layout.auspice_dataset(build)))
    targets += [str(layout.convergence_report(x)) for x in passing]
    if trait_signal:
        targets += [str(layout.trait_signal_report(x)) for x in passing]
    if (beast.get("date_randomisation") or {}).get("enabled"):
        targets += [str(layout.drt_summary(x)) for x in passing]
    note = None
    if blocked:
        pass  # blocked_warning says the comparison is withheld
    elif len(loci) > 1:
        # `rule publish` itself resolves for several loci, but `gates compare`
        # exits 2 without --locus, which would fail the end of every full run.
        note = MULTI_LOCUS_NOTE
    else:
        targets.append(str(layout.build_comparison()))
    return TargetSelection(targets, blocked, note)


def blocked_warning(blocked: list[str]) -> str:
    """The log line for loci withheld by the temporal-signal gate."""
    return (
        f"Temporal signal gate returned FAIL for: {', '.join(blocked)}. "
        "The Bayesian and Nextstrain steps for those loci are being "
        "skipped deliberately. Running BEAST on data with no clock signal "
        "returns a confident posterior for a rate that is not "
        "identifiable. The build comparison is not requested either, because "
        "it needs every locus's dataset: run it by hand "
        "(`snakemake publish`) once the blocked loci are resolved. "
        "To override, set temporal_signal.on_fail: warn."
    )
