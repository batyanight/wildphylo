"""config.py — load and validate a pathogen config.

Validation exists to catch the errors that are expensive later: a clock rate
copied from a different virus, a coordinate reference that is not in the
reference table, a host group named in `wild_groups` that no rule produces.
Each of these produces a plausible-looking result rather than a crash, which
is exactly why they need checking up front.
"""

from __future__ import annotations

import argparse
import datetime as dt
import logging
import os
import sys
from pathlib import Path
from typing import Any

import yaml

from wildphylo.beastxml import CLOCK_MODELS

log = logging.getLogger(__name__)

REQUIRED = ["id", "name", "fetch", "dates", "hosts", "tree", "beast"]
# Exactly one of these must be present: `locus` for an unsegmented pathogen,
# `loci` for a segmented one.
REQUIRED_LOCUS = ("locus", "loci")

# Every top-level key some code reads (or the template documents and the
# loader acts on). A key outside this set is warned about, so a dead key is
# caught when it is added (#14). Keys starting with "_" are loader-injected.
KNOWN_TOP_LEVEL = frozenset(
    {
        "id", "name", "virus", "scientific_name", "fetch", "dates", "hosts", "tree",
        "beast", "locus", "loci", "segments", "alignment", "exclude", "references",
        "accept_unreviewed", "temporal_signal", "subsample", "nextstrain",
    }
)  # fmt: skip

# Top-level keys validate() reads as mappings; an explicit null in one is an
# error naming the key, not a traceback (home#517).
SECTION_KEYS = (
    "fetch", "dates", "hosts", "tree", "beast", "locus", "loci",
    "temporal_signal", "virus", "segments", "references",
)  # fmt: skip

# Order-of-magnitude sanity bounds on a molecular clock, subs/site/year.
# Below: slower than most DNA viruses and host genomes. Above: faster than the
# fastest RNA viruses. A rate outside this is almost always a unit error.
RATE_FLOOR, RATE_CEILING = 1e-9, 1e-1


DEFAULT_TREE_SEED = 20260819  # the same fixed seed subsampling uses
DEFAULT_BURNIN_FRACTION = 0.10  # what the gates use when beast.burnin_fraction is absent


def burnin_percent(fraction: Any) -> int:
    """Whole-percent burn-in for logcombiner -burnin, from beast.burnin_fraction.

    int(0.29 * 100) is 28, so the conversion rounds, and refuses a fraction that
    is not a whole percent (0.125) instead of silently shifting it (home#516).
    """
    if isinstance(fraction, bool) or not isinstance(fraction, (int, float)):
        raise TypeError(f"beast.burnin_fraction must be a number, got {fraction!r}")
    pct = round(fraction * 100)
    if abs(fraction * 100 - pct) > 1e-6 or not 0 <= pct < 100:
        raise ValueError(
            f"beast.burnin_fraction = {fraction!r} must be a whole percent in "
            "[0, 0.99] (logcombiner -burnin takes an integer percentage)"
        )
    return pct


class ConfigError(Exception):
    pass


def load(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    if not path.is_file():
        raise ConfigError(f"config not found: {path}")
    cfg = yaml.safe_load(path.read_text())
    if not isinstance(cfg, dict):
        raise ConfigError(f"{path}: top level must be a mapping")
    cfg["_path"] = str(path)
    errors, warnings = validate(cfg)
    if errors:
        raise ConfigError(f"{path} is not usable:\n" + "\n".join(f"  - {e}" for e in errors))
    cfg["_warnings"] = warnings
    return cfg


def resolve_path(cfg: dict[str, Any], value: str | Path) -> Path:
    """Turn a path in a config into one that resolves from ANY working directory.

    Paths in the shipped configs are written relative to the repository root
    ("config/host_groups.tsv"), which only resolves when the command is run
    from there. That is a trap rather than a convention: running 07 from inside
    a build directory -- the natural thing to do when working on one clade --
    made hosts.table unresolvable and sent an output file to the wrong place,
    with no error, because the failure was a missing file rather than a wrong
    one.

    Resolution order:
      1. absolute paths are returned unchanged
      2. relative to the current working directory (preserves old behaviour,
         so nothing that worked before stops working)
      3. relative to each ancestor directory of the config file, nearest first
         -- which finds the repository root regardless of how deeply the
         config is nested, and without hardcoding how deep that is

    The first candidate that exists wins. If none exists the cwd-relative form
    is returned, so the error message names the path the user would expect.
    """
    p = Path(value)
    if p.is_absolute():
        return p
    if p.exists():
        return p
    cfg_path = cfg.get("_path")
    if cfg_path:
        for parent in Path(cfg_path).resolve().parents:
            candidate = parent / p
            if candidate.exists():
                return candidate
    return p


def _date_policy_error(key: str, policy: Any) -> str | None:
    """The error for an imprecise-date policy the pipeline cannot honour, or None (DR-022)."""
    if policy == "exclude":
        return (
            f"{key} is 'exclude', but nothing implements it yet: no tip is excluded and "
            "it would behave as midpoint. Use midpoint or interval"
        )
    if policy not in {"midpoint", "interval"}:
        return f"{key} must be midpoint|interval, got {policy!r}"
    return None


def validate(cfg: dict[str, Any]) -> tuple[list[str], list[str]]:
    """Return (errors, warnings). Errors block the run; warnings do not."""
    errors: list[str] = []
    warnings: list[str] = []

    errors.extend(f"missing required section: {key}" for key in REQUIRED if key not in cfg)
    warnings.extend(
        f"unknown top-level key '{key}': nothing reads it, so it has no effect"
        for key in cfg
        if key not in KNOWN_TOP_LEVEL and not str(key).startswith("_")
    )
    null_sections = [k for k in SECTION_KEYS if k in cfg and cfg[k] is None]
    errors.extend(
        f"section '{k}' is null; give it a value or remove the key" for k in null_sections
    )
    if null_sections:
        return errors, warnings
    has = [k for k in REQUIRED_LOCUS if k in cfg]
    if not has:
        errors.append("missing required section: 'locus' (unsegmented) or 'loci' (segmented)")
    elif len(has) == 2:
        errors.append(
            "config defines both 'locus' and 'loci'; use 'loci' alone for a segmented pathogen"
        )
    if errors:
        return errors, warnings

    # --- nextstrain ---
    ns_cfg = cfg.get("nextstrain")
    ack = ns_cfg.get("acknowledgement") if isinstance(ns_cfg, dict) else None
    if ack is not None and not isinstance(ack, str):
        errors.append(f"nextstrain.acknowledgement must be a string, got {ack!r}")

    # --- fetch ---
    taxid = cfg["fetch"].get("taxid")
    if not isinstance(taxid, int) or taxid <= 0:
        errors.append(f"fetch.taxid must be a positive integer, got {taxid!r}")
    if "max_records" in cfg["fetch"]:
        cap = cfg["fetch"]["max_records"]
        # bool is a subclass of int, so True would otherwise pass as a cap of 1.
        if isinstance(cap, bool) or not isinstance(cap, int) or cap < 1:
            errors.append(f"fetch.max_records must be an integer >= 1, got {cap!r}")
        else:
            warnings.append(
                f"fetch.max_records = {cap} caps the download at the first {cap} records "
                "NCBI returns: a capped fetch is a smoke test, not an analysis. Do not "
                "publish from it"
            )

    # --- dates ---
    d = cfg["dates"]
    min_year = d.get("min_year")
    max_year = d.get("max_year") or dt.date.today().year + 1
    if not isinstance(min_year, int):
        errors.append("dates.min_year must be an integer")
    elif min_year < 1800:
        warnings.append(
            f"dates.min_year = {min_year} is very permissive; it will admit "
            "typo'd years that can distort a calibration"
        )
    if isinstance(min_year, int) and min_year >= max_year:
        errors.append(f"dates.min_year ({min_year}) >= max_year ({max_year})")
    policy = d.get("imprecise_date_policy", "midpoint")
    policy_error = _date_policy_error("dates.imprecise_date_policy", policy)
    if policy_error:
        errors.append(policy_error)

    # --- tree ---
    fast = cfg["tree"].get("fast", False)
    if not isinstance(fast, bool):
        errors.append(f"tree.fast must be true or false, got {fast!r}")
    # IQ-TREE's search is stochastic; without a fixed seed two builds of the
    # same alignment give different trees, and the temporal gate's numbers
    # move with them. The seed is part of the analysis, so it lives here.
    seed = cfg["tree"].get("seed", DEFAULT_TREE_SEED)
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        errors.append(f"tree.seed must be a non-negative integer, got {seed!r}")

    # --- segmented pathogens ---
    segmented = (cfg.get("virus") or {}).get("segmented", False)
    loci = cfg.get("loci")

    if loci is not None:
        if not isinstance(loci, list) or not loci:
            errors.append("loci must be a non-empty list")
            return errors, warnings
        names = [entry.get("name") for entry in loci]
        errors.extend(
            f"loci[{i}].name must be a non-empty string, got {name!r}"
            for i, name in enumerate(names)
            if not isinstance(name, str) or not name
        )
        if len(set(names)) != len(names):
            errors.append(f"duplicate locus names in loci: {names}")
        analysed = [entry for entry in loci if entry.get("analyse")]
        if not analysed:
            errors.append("no locus has analyse: true; nothing would be built")
        if not segmented:
            warnings.append(
                "config defines multiple loci but virus.segmented is false. If "
                "these really are segments, set it -- the congruence gate and "
                "the reassortment screen both key off that flag"
            )

        seg_cfg = cfg.get("segments") or {}
        if segmented:
            if len(analysed) < 2:
                warnings.append(
                    f"only {len(analysed)} locus marked analyse: true on a "
                    "segmented pathogen. Congruence cannot be assessed from "
                    "one tree, so reassortment would go undetected"
                )
            elif len(analysed) == 2:
                warnings.append(
                    "two analysed segments give a single pairwise RF value. "
                    "Three or more makes it possible to tell which segment is "
                    "the odd one out"
                )
            if not seg_cfg.get("congruence_gate", True):
                warnings.append(
                    "segments.congruence_gate is off; segment topologies will "
                    "not be compared and reassortants will not be flagged"
                )

        # Per-locus clock priors get the same scrutiny as a global one.
        for entry in analysed:
            lr = entry.get("clock_rate_prior")
            if lr is not None:
                try:
                    lr = float(lr)
                except (TypeError, ValueError):
                    errors.append(
                        f"loci[{entry.get('name')}].clock_rate_prior is not a number: {lr!r}"
                    )
                    continue
                if not (RATE_FLOOR <= lr <= RATE_CEILING):
                    errors.append(
                        f"loci[{entry.get('name')}].clock_rate_prior {lr:g} is "
                        f"outside [{RATE_FLOOR:g}, {RATE_CEILING:g}]"
                    )
                elif not entry.get("clock_rate_source"):
                    warnings.append(
                        f"loci[{entry.get('name')}] sets a clock prior with no clock_rate_source"
                    )
            pol = entry.get("imprecise_date_policy")
            policy_error = (
                _date_policy_error(f"loci[{entry.get('name')}].imprecise_date_policy", pol)
                if pol
                else None
            )
            if policy_error:
                errors.append(policy_error)

        vp = cfg.get("hosts", {}).get("vector_policy")
        if vp and vp not in {"exclude", "state", "annotate"}:
            errors.append(f"hosts.vector_policy must be exclude|state|annotate, got {vp!r}")
        if vp == "state":
            warnings.append(
                "hosts.vector_policy is 'state': every transition rate to or "
                "from the vector will reflect where sequences were sampled "
                "rather than where the virus is maintained"
            )

        errors.extend(
            f"loci[{entry.get('name')}].aliases must list at least one name"
            for entry in loci
            if not entry.get("aliases")
        )
        return _finish(cfg, errors, warnings)

    if segmented:
        warnings.append(
            "virus.segmented is true but the config defines a single `locus`. "
            "Only that one segment will be analysed, and reassortment will be "
            "invisible"
        )

    # --- locus (unsegmented) ---
    loc = cfg["locus"]
    loc_name = loc.get("name")
    if not isinstance(loc_name, str) or not loc_name:
        errors.append(f"locus.name must be a non-empty string, got {loc_name!r}")
    if not loc.get("aliases"):
        errors.append(
            "locus.aliases must list at least one name; GenBank "
            "annotates the same gene inconsistently"
        )
    ref = loc.get("coordinate_reference") or {}
    cds = ref.get("cds")
    if cds and len(cds) == 2:
        try:
            span = int(cds[1]) - int(cds[0]) + 1
            if span % 3:
                errors.append(
                    f"locus.coordinate_reference.cds {cds} spans {span} nt = "
                    f"{span / 3:.2f} codons. A CDS must be a multiple of 3; this "
                    "one cannot be translated and would silently break any "
                    "codon-aware annotation downstream"
                )
            exp = loc.get("expected_length")
            if exp and span != exp:
                warnings.append(
                    f"locus.coordinate_reference.cds spans {span} nt but "
                    f"locus.expected_length is {exp}; one of them is wrong"
                )
        except (TypeError, ValueError):
            errors.append(f"locus.coordinate_reference.cds is not a pair of integers: {cds!r}")
    if not ref.get("accession"):
        warnings.append(
            "locus.coordinate_reference.accession is unset. `auspice entropy` "
            "will use the least-gapped sequence of the alignment as the coordinate "
            "reference, which can change when the dataset changes and silently "
            "invalidate saved coordinates"
        )

    return _finish(cfg, errors, warnings)


def _finish(
    cfg: dict[str, Any], errors: list[str], warnings: list[str]
) -> tuple[list[str], list[str]]:
    """Checks that apply to segmented and unsegmented configs alike."""
    # --- hosts ---
    h = cfg["hosts"]
    table_path = resolve_path(cfg, h.get("table", ""))
    declared_groups: set[str] = set()
    if table_path.is_file():
        try:
            from wildphylo.hosts import audit_host_table, load_host_table

            rules = load_host_table(table_path)
            declared_groups = {r.group for r in rules}
            warnings.extend(f"host table: {w}" for w in audit_host_table(rules))
        except Exception as e:  # noqa: BLE001 - any parse failure becomes a reported config error
            errors.append(f"hosts.table could not be parsed: {e}")
    else:
        errors.append(f"hosts.table not found: {table_path}")

    # An absent or empty wild_groups is reported here because `beast subsample`
    # refuses an absent key outright and treats an empty list as empty. The
    # template ships `wild_groups: []`, so a config derived from it reaches
    # subsampling with no wild host groups and the wild-first prioritisation
    # silently does nothing.
    if "wild_groups" not in h:
        warnings.append(
            "hosts.wild_groups is not set; `beast subsample` requires it and will "
            "refuse this config. Declare it, as an empty list if this pathogen "
            "has no wild host groups"
        )
    elif h["wild_groups"] is None:
        errors.append("hosts.wild_groups is null; give it a list or remove the key")
    elif not h["wild_groups"]:
        warnings.append(
            "hosts.wild_groups is empty, so no host group counts as wildlife and "
            "subsampling will not prioritise wild sequences. Set it unless that "
            "is deliberate"
        )

    if declared_groups:
        warnings.extend(
            f"hosts.wild_groups lists {g!r}, which no rule in the host "
            "table produces; it will never match anything"
            for g in h.get("wild_groups") or []
            if g not in declared_groups
        )
        # A dta_states key the table never produces is a merge that can never
        # fire, and it misrepresents the model: `domestic_cat: felid` read as
        # though domestic cats were pooled with wild felids when the table
        # files domestic cat under `other`.
        warnings.extend(
            f"hosts.dta_states maps {g!r} to a trait state, but no rule in "
            "the host table produces that group; the mapping never fires"
            for g in (h.get("dta_states") or {})
            if g not in declared_groups
        )

    # --- beast ---
    b = cfg["beast"]
    if "burnin_fraction" in b:
        try:
            burnin_percent(b["burnin_fraction"])
        except (TypeError, ValueError) as exc:
            errors.append(str(exc))
    clock_model = b.get("clock_model", "relaxed_lognormal")
    if clock_model not in CLOCK_MODELS:
        errors.append(
            f"beast.clock_model is {clock_model!r}; expected one of {', '.join(CLOCK_MODELS)}"
        )
    rate = b.get("clock_rate_prior")
    if rate is not None:
        try:
            rate = float(rate)
        except (TypeError, ValueError):
            errors.append(f"beast.clock_rate_prior is not a number: {rate!r}")
            rate = None
    if rate is not None:
        if not (RATE_FLOOR <= rate <= RATE_CEILING):
            errors.append(
                f"beast.clock_rate_prior = {rate:g} subs/site/yr is outside "
                f"[{RATE_FLOOR:g}, {RATE_CEILING:g}]; check the units"
            )
        if not b.get("clock_rate_source"):
            warnings.append(
                "beast.clock_rate_prior is set but clock_rate_source is empty. "
                "A clock prior with no citation is the single easiest way to "
                "carry an assumption from one pathogen into another"
            )
    else:
        warnings.append(
            "beast.clock_rate_prior is null; the prior will be centred on the "
            "root-to-tip slope from your own data. This is the right default "
            "for a new pathogen but check the resulting prior before the run"
        )

    if b.get("n_chains", 1) < 2:
        warnings.append(
            "beast.n_chains < 2: convergence cannot be assessed from a single "
            "chain, only non-convergence"
        )
    seeds = b.get("seeds") or []
    if len(seeds) < b.get("n_chains", 1):
        errors.append(
            f"beast.seeds has {len(seeds)} entries but n_chains is "
            f"{b.get('n_chains')}; runs would not be reproducible"
        )
    if len(set(seeds)) != len(seeds):
        errors.append("beast.seeds contains duplicates; chains would be identical")

    dt_cfg = b.get("discrete_trait") or {}
    if dt_cfg.get("enabled") and declared_groups:
        trait = dt_cfg.get("trait", "host_group")
        if trait != "host_group":
            warnings.append(
                f"beast.discrete_trait.trait is {trait!r}; only 'host_group' is "
                "populated by the curation step"
            )
        # Count states AFTER the declared collapse, not raw host-table groups.
        # Counting before the map reports a rate count the analysis will never
        # use, and contradicts preflight.check_trait_states.
        mapping = h.get("dta_states") or {}
        if mapping:
            states = {mapping[g] for g in declared_groups if g in mapping}
            other = h.get("dta_other")
            if other:
                states.add(other)
            unmapped = sorted(g for g in declared_groups if g not in mapping)
            if unmapped and not other:
                warnings.append(
                    "host groups absent from hosts.dta_states and excluded "
                    f"from the trait analysis: {', '.join(unmapped)}"
                )
            n_states = len(states)
        else:
            n_states = len(declared_groups)
            warnings.append(
                "hosts.dta_states is unset, so every host group becomes a "
                "trait state and the state count depends on which sequences "
                "happen to be subsampled"
            )
        if dt_cfg.get("symmetric", True):
            n_rates = n_states * (n_states - 1) // 2
        else:
            n_rates = n_states * (n_states - 1)
        warnings.append(
            f"discrete trait has {n_states} states -> {n_rates} transition "
            "rates to estimate. Rates far outnumbering informative transitions "
            "is the usual cause of an unresolved root"
        )

    # --- trait-signal gate (tip-label randomisation) ---
    # Validated whenever the trait block exists, not only when dta_states is
    # declared, so a typo in these keys is caught rather than silently
    # defaulting the gate back on or off.
    if dt_cfg.get("enabled"):
        if dt_cfg.get("on_no_signal") not in {"stop", "warn", None}:
            errors.append("beast.discrete_trait.on_no_signal must be stop|warn")
        perms = dt_cfg.get("signal_permutations")
        if perms is not None:
            if not isinstance(perms, int) or perms < 1:
                errors.append(
                    "beast.discrete_trait.signal_permutations must be a positive integer"
                )
            elif perms < 99:
                warnings.append(
                    f"beast.discrete_trait.signal_permutations = {perms}: the "
                    f"smallest p obtainable is 1/{perms + 1} = "
                    f"{1 / (perms + 1):.3f}, so the gate cannot return a "
                    "conventionally significant result"
                )
        if dt_cfg.get("signal_gate") is False:
            warnings.append(
                "beast.discrete_trait.signal_gate = false: the tip-label "
                "randomisation test is disabled. The analysis will still "
                "produce a transition table; nothing will check whether the "
                "host labels are associated with the tree at all"
            )
        elif dt_cfg.get("on_no_signal") == "warn":
            warnings.append(
                "beast.discrete_trait.on_no_signal = warn: a trait with no "
                "demonstrated association with the phylogeny will still be "
                "published, and its transition table will look no different "
                "from a supported one"
            )

    # --- date-randomisation test ---
    dr = b.get("date_randomisation") or {}
    if dr.get("enabled"):
        if dr.get("on_fail") not in {"stop", "warn", None}:
            errors.append("beast.date_randomisation.on_fail must be stop|warn")
        n_rep = dr.get("replicates", 0)
        if n_rep and n_rep < 10:
            warnings.append(
                f"beast.date_randomisation.replicates = {n_rep}: with fewer "
                "than about ten, the envelope of randomised rates is too "
                "poorly estimated for a non-overlap result to mean much"
            )

    # --- temporal gate ---
    ts = cfg.get("temporal_signal", {})
    if "on_fail" in ts and ts["on_fail"] not in {"stop", "warn"}:
        errors.append(
            "temporal_signal.on_fail must be stop|warn (omit the key for stop; "
            "an explicit null is no policy and would let a failing locus through)"
        )
    if ts.get("on_fail") == "warn":
        warnings.append(
            "temporal_signal.on_fail = warn: a dataset with no clock signal "
            "will still be handed to BEAST, which will return a confident "
            "posterior for a rate that is not identifiable"
        )

    return errors, warnings


def main(argv: list[str] | None = None) -> int:
    """Validate configs from the command line.

        python -m wildphylo.config config/pathogen/*.yaml

    Exists so CI does not have to embed Python inside a YAML block scalar --
    which is how ci.yml was silently made invalid, meaning no CI ran at all.
    Emits GitHub Actions annotations when running under Actions.
    """
    # Output is the CLI's product (read by CI), so it goes to stdout verbatim:
    # a message-only handler on the module logger, removed on exit.
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("%(message)s"))
    log.addHandler(handler)
    previous = (log.level, log.propagate)
    log.setLevel(logging.INFO)
    log.propagate = False
    try:
        return _run_cli(argv)
    finally:
        log.removeHandler(handler)
        log.setLevel(previous[0])
        log.propagate = previous[1]


def _run_cli(argv: list[str] | None) -> int:
    """Run the validation loop; split out so main() can own the log handler."""
    ap = argparse.ArgumentParser(description="Validate pathogen configs.")
    ap.add_argument("configs", nargs="+")
    ap.add_argument("--strict", action="store_true", help="Treat warnings as failures.")
    a = ap.parse_args(argv)

    gha = bool(os.environ.get("GITHUB_ACTIONS"))
    failed = 0
    for path in a.configs:
        name = Path(path).name
        if name.startswith("_"):
            log.info("skip     %s (template)", path)
            continue
        try:
            cfg = load(path)
        except ConfigError as e:
            failed += 1
            msg = str(e).replace("\n", " ")
            log.info(f"::error file={path}::{msg}" if gha else f"INVALID  {path}\n{e}")
            continue
        log.info("valid    %s  (%s)", path, cfg["name"])
        for w in cfg.get("_warnings", []):
            log.info(f"::warning file={path}::{w}" if gha else f"  warn   {w}")
            if a.strict:
                failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
