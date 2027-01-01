# SPEC: the pathogen config contract

Status: draft, written from the code on 2026-12-14. The code is the fact. Where `config/pathogen/_template.yaml` or a docstring disagrees with the code, this document says what the code does and records the disagreement as a defect.

Evidence standard. Every key below was traced to the module that reads it, with the file and the function or constant that reads it (Snakefile reads name the rule or block). "Not read" means a grep over `src/wildphylo` found no read of the key outside `config.py`, which only validates. Grep does not see a read through an unusual variable name, so "not read" carries that limit. The statements about which keys the Snakefile requires were tested by dry runs of a minimal config (see "Worked minimal config").

Terms follow `GLOSSARY.md`. The glossary has no term for a key that is accepted but never read, so this document says "unread key". It also has no term for the Snakefile's own config reads (`build_date`, `accept_unreviewed`) or for `whole_genome`; they are named by their key.

## What the contract is

A pathogen config is the complete description of one analysis. Code holds nothing pathogen-specific (CLAUDE.md, Rules), so every taxon, length bound, host list, date bound, prior and publication field comes from this file or from a file it points to (`hosts.table`, `exclude.vaccine_patterns_file`, `references.table`).

Three things this contract does not promise:

1. A config that passes `wildphylo config validate` is not thereby a config that will run. `validate()` requires seven sections; the Snakefile hard-indexes three more and a further set of keys (see "What must be present").
2. A config that runs is not thereby a config that gives a usable result. Several scientific errors are warnings, and several are not detected at all (see "Configs that validate and are still wrong").
3. A key in the template is not thereby a key that does anything. Seventeen template keys are unread (see "Defect list A").

Loading. `config.load()` (`config.py`, `load()`) parses the YAML, adds `_path`, calls `validate()`, raises `ConfigError` listing every error, and otherwise stores the warnings in `cfg["_warnings"]` (`config.py`, `load()`). The Snakefile does not call `load()`. Snakemake's `--configfile` loads the YAML itself, so the Snakefile sets `config["_path"]` from `workflow.configfiles[0]`, calls `cfgmod.validate(config)`, raises `WorkflowError` on errors and logs warnings to the Snakemake logger (all four in the Snakefile, configuration block). It never sets `_warnings`; the provenance rule records the module-level `warnings` list (Snakefile, rule `provenance`). `_path` and `_warnings` are injected by code and must not appear in a config file.

Paths. A relative path in a config (`hosts.table`, `references.table`, `exclude.vaccine_patterns_file`) resolves through `resolve_path` (`config.py`, `resolve_path()`): absolute as given, else relative to the working directory, else relative to each ancestor of the config file, nearest first. `exclude.vaccine_patterns_file` is read through `resolve_path` in `_curate`. A limit remains for `hosts.table` in a Snakemake run: the curate rule takes the raw value as a Snakemake input (`config["hosts"]["table"]`, Snakefile, rule `curate`), so a relative `hosts.table` that `resolve_path` would find through a config-file ancestor can still be a missing input when the working directory is not the repo root. Read from the code, not reproduced in a run. Run Snakemake from the repo root, or use absolute paths.

## What must be present

Three layers, from weakest to strongest.

Layer 1, enforced by `validate()` (`config.py`, `REQUIRED`, `validate()`). Top-level keys `id`, `name`, `fetch`, `dates`, `hosts`, `tree`, `beast`, and exactly one of `locus` or `loci`. If any is missing, `validate()` returns at once (`config.py`, `validate()`) and checks nothing else.

Layer 2, enforced by `validate()` one level down. `fetch.taxid` positive integer (`config.py`, `validate()`). `dates.min_year` integer (`config.py`, `validate()`). `hosts.table` names a parsable file (`config.py`, `_finish()`). `beast.seeds` has at least `beast.n_chains` distinct entries, where `n_chains` defaults to 1 (`config.py`, `_finish()`), so `beast.seeds` must have at least one entry. `locus.aliases`, or `aliases` on every entry of `loci`, non-empty (`config.py`, `validate()`).

Layer 3, required by the Snakefile and not by `validate()`. A config missing any of these passes validation and dies with a bare `KeyError` when Snakemake builds the DAG, before any download:

| Key | Snakefile line | Failure |
|---|---|---|
| `nextstrain.build_name` | 90, 184 | KeyError at parse |
| `locus.name` (single `locus` config) | 87 | KeyError at parse if `validate()` is skipped. `validate()` now reports a missing, empty or non-string `locus.name`, and the same for each `loci[i].name`, as an error (wildphylo#15). |
| `alignment.mafft_args` | 289 | KeyError at parse if `alignment` is absent, or present with other keys but not this one. TypeError only if `alignment:` is null or empty (`None` is not subscriptable). |
| `tree.model` | 312 | KeyError at parse |
| `subsample.target_tips`, `subsample.seed`, `subsample.year_bin` | 403-405 | KeyError at parse |
| `beast.date_randomisation` (the section) and its `replicates` | 556 | KeyError at parse, even when `date_randomisation.enabled` is false. Snakefile, rule `drt_summary` hard-indexes `config["beast"]["date_randomisation"]["replicates"]`, so deleting the whole section fails too. The section is required. |
| `beast.burnin_fraction` | 520 | Not a parse failure. The lookup is inside a lambda in the `params` of Snakefile, rule `mcc_tree` and a dry run passes without it. The convergence, trait-signal and date-randomisation gates fall back to 0.10 when it is absent (`gates.py`, `convergence()`, `trait_signal()`, `drt()`), so only the `mcc_tree` rule fails, after every BEAST chain and the convergence gate have run. |

Verification: each parse-time row was produced by deleting that key from a validating config and running `snakemake -n`. The `burnin_fraction` row was produced the same way and the dry run succeeded.

Defect: the effective required set is the union of the three layers and is written nowhere else. The template comment at lines 7-8 says the dry run "validates the config and will tell you what is wrong before anything downloads". That is true for layer 1 and 2 only.

## Section reference

Column meaning. Required: "V" validate() enforces it, "S" the Snakefile indexes it, "no" optional. Default: what the code uses when the key is absent, or "none" when absence is an error or the feature turns off. The template column notes only where the template value differs from the code default.

### Top level

| Key | Type | Required | Default | Read by |
|---|---|---|---|---|
| `id` | string | V | none | Snakefile, configuration block (`PATHOGEN`; names `builds/<id>/`), `layout.py`, `from_config()`, `at()`, curate.py (log), `auspice.py`, `dataset()` (title fallback) |
| `name` | string | V | none | `config.py`, `_run_cli()` output, curate.py log |
| `scientific_name` | string | no | not read | Defect list A |
| `virus` | mapping | no | absent means `segmented: false` | `config.py`, `validate()`; Snakefile, configuration block (`SEGMENTED`); `preflight.py`, `check_clock_prior()`. Absent from the template (Defect list B) |
| `build_date` | `YYYYMMDD` string | no | today | Snakefile, configuration block (`BUILD`), passed as `--config build_date=`. Not a file key by convention (GLOSSARY: build date). |
| `accept_unreviewed` | bool | no | false | Snakefile, rule `review_gate`. Passes `--accept-unreviewed` to the review gate. Absent from the template. |

`virus` keys:

| Key | Type | Default | Effect |
|---|---|---|---|
| `virus.segmented` | bool | false | Turns on the segment checks in validate() (`config.py`, `validate()`), the congruence gate (Snakefile, configuration block, `CONGRUENCE`) and the isolate key. Only meaningful with `loci`. |
| `virus.reassortment_expected` | | | Removed 2026-12-30 (DR-016, home#586). Read by no code since the concatenate check was dropped (home#372, 2026-12-16). A config that still sets it is ignored without a message. |
| `virus.expected_rate_range` | `[lo, hi]` | none | Read and applied in `preflight.py`, `check_clock_prior()`, only when `beast.clock_rate_prior` is non-null (a null prior returns early). A prior outside the range is a warning, not an error. |

### fetch

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `fetch.taxid` | int | V | none | positive int | `config.py`, `validate()`; `fetch.py`, `build_query()` (`txid<N>[Organism:exp]`) |
| `fetch.query_filter` | string | no | none | a boolean fragment. A value starting `AND `, `NOT ` or `OR ` is appended as is, anything else is joined with AND | `fetch.py`, `build_query()` |
| `fetch.min_length` | int | no | 300 (was 200 before 2026-12-30, DR-023) | any | `fetch.py`, `build_query()` |
| `fetch.max_length` | int | no | 50000 | any | `fetch.py`, `build_query()` |
| `fetch.batch_size` | int | no | 200 | any | `fetch.py`, `_download()` |
| `fetch.max_records` | int | no | no cap | int >= 1, not bool | `config.py`, `validate()`. Always warns when set. |

The template sets `min_length: 300` and the code default is now 300 as well (DR-023, 2026-12-30). It was 200.

`fetch.max_records` makes a capped fetch (GLOSSARY): a smoke dataset, never an analysis.

### locus and loci

Exactly one of `locus` (mapping, unsegmented) or `loci` (non-empty list, segmented). Both is an error (`config.py`, `validate()`).

Keys of `locus`, and of each entry of `loci`:

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `name` | string | S | none | unique across `loci` (`config.py`, `validate()`) | Snakefile, configuration block (`LOCI`); becomes the `{locus}` wildcard |
| `aliases` | list of strings | V | none | at least one | `config.py`, `validate()`; `curate.py`, `extract_locus()` |
| `expected_length` | int | no | none | any | `curate.py`, `extract_locus()`, `_curate()`; `config.py`, `validate()` |
| `min_usable_length` | int | no | 300 on all three paths (DR-023, 2026-12-30; the annotation-extraction path used 0) | any | `curate.py`, `extract_locus()`, `_curate()` |
| `length_tolerance` | float | no | 0.15 | any | `curate.py`, `extract_locus()` |
| `annotation_overlength_tolerance` | float | no | 0.02 | any | `curate.py`, `extract_locus()` |
| `coordinate_reference.accession` | string or null | no | null | any | Warns when unset (`config.py`, `validate()`). `wildphylo auspice entropy` uses it as the coordinate reference when a sequence with that accession, with or without its version, is in the alignment; otherwise it logs a warning naming the accession and uses the least-gapped sequence. An explicit `--reference` wins; `--auto-reference` ignores it. With `loci`, the entry named by `--locus` is read (wildphylo#15, home#582). |
| `coordinate_reference.cds` | `[start, end]` | no | null | two ints, span a multiple of 3 | validate() only (`config.py`, `validate()`). Error if the span is not a multiple of 3 or the pair is not integers. A list of any other length (for example three elements) is silently ignored (`config.py`, `validate()`, `len(cds) == 2`). |
| `product`, `coordinate_reference.strain`, `coordinate_reference.lineage` | string | no | not read | Defect list A |

Fixed 2026-12-30 (DR-023): `min_usable_length` had two defaults, 300 in `curate.py`, `extract_locus()` and `_curate()` and 0 in `curate.py`, `extract_by_annotation()`, the annotation-extraction branch, where the `_too_short` tag could never fire. All three now use one private constant, 300. A pathogen-repo config that left the key out gets the new default on that path.

Two more hardcoded length rules in curate.py. The `needs_review` flag `length_implausible` uses a fixed 1.15 times `expected_length` cap (`curate.py`, `_curate()`), independent of `length_tolerance` and `annotation_overlength_tolerance`. It and the short-record flag (`curate.py`, `_curate()`) apply to every config, with the multi-locus rule above.

Keys that `validate()` checks only on an entry of `loci`. The code also reads `segment`, `clock_rate_prior`, `clock_rate_source` and `imprecise_date_policy` from a single `locus` block (`curate.py`, `loci_of()` returns `dict(cfg["locus"])`; `beast.py`, `_locus_config()` does the same; `beast.py`, `_xml()` and `beastxml.py`, `resolve_clock_rate()` then read them), but validate() does not check them there (the check in `config.py`, `validate()` is in the `loci` branch), so a bad prior or policy on a single `locus` is accepted unchecked:

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `analyse` | bool | false | at least one entry must be true (`config.py`, `validate()`) | `config.py`, `validate()`; Snakefile, configuration block (`LOCI`); `stepargs.py`, `loci()`; `curate.py`, `loci_of()` |
| `segment` | string | none | matched against the record's segment qualifier | `curate.py`, `extract_locus()` |
| `clock_rate_prior` | float | falls back to `beast.clock_rate_prior` | in [1e-9, 1e-1] (checked on `loci` only) | `config.py`, `validate()`; `beastxml.py`, `resolve_clock_rate()` |
| `clock_rate_source` | string | none | any | `config.py`, `validate()`; `beastxml.py`, `resolve_clock_rate()` |
| `imprecise_date_policy` | string | falls back to `dates.imprecise_date_policy` | midpoint, interval. `exclude` is an error (DR-022). Only `interval` is acted on; see the dates section. | `config.py`, `validate()`; `beast.py`, `_xml()` |

`whole_genome`. DR-013 (accepted) declares `locus.whole_genome: true`: `aliases` is then not required, extraction looks for no named feature, and records are filtered on nucleotide completeness against `coordinate_reference`. No such key is read anywhere in `src/wildphylo` or `tests` (grep). Today `locus.aliases` is required unconditionally (`config.py`, `validate()`), so a whole-genome config that follows DR-013 fails validation. The decision is recorded and the implementation is not. Until it is, a whole-genome build has to supply aliases it does not need, which is the misstatement DR-013 was written to avoid.

### dates

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `dates.min_year` | int | V | none | int, less than `max_year`; below 1800 warns | `config.py`, `validate()`; `curate.py`, `_curate()` |
| `dates.max_year` | int or null | no | current year plus 1 | int | `config.py`, `validate()`; `dates.py`, `parse_collection_date()` (called from `curate.py`, `_curate()`) |
| `dates.imprecise_date_policy` | string | no | `midpoint` | midpoint, interval; `exclude` is a validation error (DR-022) | `config.py`, `_date_policy_error()`; `beast.py`, `_xml()`; `preflight.py`, `check_convergence()` |

`exclude` is refused by validate(), at the top level and per locus, since 2026-12-30 (DR-022): nothing excludes tips, so it behaved as `midpoint`. The error names `midpoint` and `interval`. Only `interval` changes behaviour (`beastxml.py`, `tip_date_blocks()`; `beast.py`, `_xml()`). Under `interval`, `beast xml` exits 1 before writing any file when a tip would get a fixed date although it is not day-precise (DR-020): no or unreadable metadata, or a tip missing from it, or a tip that is not day-precision with blank or zero `date_uncertainty_years`. The date-randomisation replicates use the same `date_policy` as the real chain (`beast.py`, `_randomised_xml()`, #13), so the test runs the same dating model.

Defect: the template sets `imprecise_date_policy: interval` (template line 61); the code default is `midpoint`. Omitting the key changes how every tip date is treated.

A correction to the audit this spec was built from: that audit said an absent `max_year` is unbounded in curate. It is not. curate.py passes `None` and `parse_collection_date` replaces it with the current year plus 1 (`dates.py`, `parse_collection_date()`). Validation and curation agree.

### segments

Read only when `loci` is set. In validate() the checks run only when `virus.segmented` is also true (`config.py`, `validate()`); with `loci` and `segmented: false` the section is parsed but only a warning is issued (`config.py`, `validate()`). Absent from the template except as a commented block (template lines 63-73).

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `segments.congruence_gate` | bool | true | any | `config.py`, `validate()`; Snakefile, configuration block (`CONGRUENCE`) |
| `segments.collapse_support` | number | 70.0 | any. A negative number disables collapsing (`gates.py`, `congruence()`). Compared with the node's support; for a combined support label (`SH-aLRT/UFboot`) that is the UFboot value (DR-019). | `gates.py`, `congruence()`; `segments.py`, `assess_congruence()` |
| `segments.reassortant_threshold` | number | 0.6 | any | `gates.py`, `congruence()`; `segments.py`, `assess_congruence()` |
| `segments.isolate_key` | string | `isolate` | any | `curate.py`, `_curate()`. Has effect only when more than one locus is analysed (`use_isolate = len(loci) > 1`, `curate.py`, `_curate()`). |
| `segments.concatenate` | string | none | template says never, if_congruent, always | `config.py`, `validate()` only. Only `always` is acted on, and only to raise an error (with `reassortment_expected`) or a warning. `never` and `if_congruent` change nothing. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**
| `segments.exclude_reassortants_from_dta` | bool | not read | Defect list A |

### hosts

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `hosts.table` | path | V | none | a file `load_host_table` parses | `config.py`, `_finish()`; `curate.py`, `_curate()`; Snakefile, rule `curate` |
| `hosts.wild_groups` | list of host groups | no | none: an omitted key is a usage error in `beast subsample` (DR-015) | groups the table produces; others warn. `wild_groups: null` is a validation error ("hosts.wild_groups is null; give it a list or remove the key"); an empty list is a warning. Write `[]` for no wild groups; omitting the key is a validate() warning and a `beast subsample` usage error. | `beast.py`, `subsample()` |
| `hosts.reservoir_candidates` | | | Removed 2026-12-30 under DR-016 | Nothing read it. A config that still sets it is ignored without a message. | |
| `hosts.min_group_size` | int | no | 5 | any | `preflight.py`, `check_trait_states()`, which `beast.py`, `_xml()` calls when `beast.discrete_trait.enabled` is true, `--no-trait` is not given and a config is given (see below). A host group below it is a warning. |
| `hosts.dta_states` | mapping group to state | no | each host group is its own state | keys the table does not produce warn. A host group absent from the map is pooled into `hosts.dta_other` when that names a state; when it is null `beast xml` refuses (`beast.py`, `_discrete_trait()`), and `gates trait-signal` prunes those tips. | `config.py`, `_finish()`; `beast.py`, `_discrete_trait()`; `auspice.py`, `dataset()`; `gates.py`, `trait_signal()`. `preflight.py`, `check_trait_states()` also reads it (called from `beast.py`, `_xml()`). |
| `hosts.dta_other` | string | no | unmapped host groups become `?` (ambiguous) | any. `beast xml` and `gates trait-signal` both pool unmapped host groups into it (`beast.py`, `_discrete_trait()`, gates.py trait_signal). | `config.py`, `_finish()` (the validator's printed state count only); `preflight.py`, `check_trait_states()` (called from `beast.py`, `_xml()`) |
| `hosts.vector_policy` | string | no | none | exclude, state, annotate | `config.py`, `validate()`, only for `loci` configs. validate() only: `exclude` and `annotate` change nothing downstream. Unread key, high risk. |

Defect, now fixed (DR-015): `wild_groups` used to fall back to `DEFAULT_WILD_GROUPS`, a hardcoded CDV carnivore set, whenever the configured value was empty or absent. The constant is deleted. `beast.py`, `subsample()` returns a UsageError when `hosts.wild_groups` is absent and reads an empty list as empty, and validate() warns in both cases (`config.py`, `validate()`). The template ships `wild_groups: []`, so a config derived from it has no wild host groups and the wild-first prioritisation does nothing.

`hosts.dta_states` sets the number of trait states and so the number of transition rates BEAST estimates. `hosts.dta_other` adds one: `beast xml` pools unmapped host groups into that state (`beast.py`, `_discrete_trait()`), and `gates trait-signal` tests the same pooled state. `preflight.check_trait_states` (`preflight.py`) is called by `beast.py`, `_xml()` when `beast.discrete_trait.enabled` is true, `--no-trait` is not given and a config is given, so the min_group_size and dta_other checks there run before the XML is written: a host group below `min_group_size` is a warning, and an unmapped host group with a null `hosts.dta_other` is an error. Both keys are absent from the template. A config made from the template triggers the "dta_states is unset" warning (`config.py`, `_finish()`) as soon as the discrete trait is enabled.

`hosts.table` is a TSV of `pattern`, `canonical_name`, `functional_group`; patterns match on word boundaries, `/slashes/` mark a regex, specific patterns must precede general ones (template lines 76-80). `audit_host_table` reports shadowed rules as warnings (`config.py`, `_finish()`).

### exclude

| Key | Type | Default | Read by |
|---|---|---|---|
| `exclude.vaccine_patterns_file` | path | no exclusion | `curate.py`, `_curate()` |
| `exclude.lab_passaged` | bool | not read | Defect list A |

Defect, silent: `load_vaccine_patterns` returns an empty list when the path is unset or the file does not exist (`curate.py`, `load_vaccine_patterns()`). A mistyped path means no vaccine strain is excluded, with no warning from validate() or the loader.

### references

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `references.include_as_anchors` | bool | false | any | `curate.py`, `load_reference_anchors()` |
| `references.table` | path or null | none | TSV of anchors | `curate.py`, `load_reference_anchors()`. Read only when `include_as_anchors` is true. A missing file, or no `table`, with the flag on raises ValueError in `load_reference_anchors()`; validate() does not report it. |
| `references.assign_from` | | | Removed 2026-12-30 under DR-016 | Nothing read it. A config that still sets it is ignored without a message. |
| `references.expected_lineages` | list | not read | Defect list A |

With `include_as_anchors: false`, `references.table` is never opened (`curate.py`, `load_reference_anchors()` returns `{}`). Anchors are the lineage references admitted to the alignment and tree and excluded from the clock, the subsample and the trait analysis (`curate.py`, `load_reference_anchors()`).

### alignment

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `alignment.mafft_args` | string | S | none | Snakefile, rule `align` |
| `alignment.max_gap_fraction` | float | no | 0.5 | `align.py`, `DEFAULT_GAP_THRESHOLD`, `_resolve_thresholds()` |
| `alignment.min_identity_to_consensus` | float | no | 0.80 | `align.py`, `DEFAULT_IDENTITY_THRESHOLD`, `_resolve_thresholds()` |
| `alignment.max_ambiguity_fraction` | float | no | 0.05 | `align.py`, `DEFAULT_AMBIGUITY_THRESHOLD`, `_resolve_thresholds()` |
| `alignment.aligner`, `alignment.trim` | | | not read | Defect list A |

The Snakefile hardcodes `threads: 4` for the MAFFT rule (Snakefile, rule `align`).

Defect: the template sets `max_gap_fraction: 0.60` (template line 103); the code default is 0.5. Config values win when present (`align.py`, `_resolve_thresholds()`), and a config that cannot be read raises instead of falling back (`align.py`, `_resolve_thresholds()`).

### tree

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `tree.model` | string | S | none | an IQ-TREE `-m` argument | Snakefile, rule `ml_tree` |
| `tree.ufboot` | int | no | flag omitted | falsy omits `-B` | Snakefile, rule `ml_tree` |
| `tree.alrt` | int | no | flag omitted | falsy omits `-alrt` | Snakefile, rule `ml_tree` |
| `tree.fast` | bool | no | false | bool only | `config.py`, `validate()`; Snakefile, rule `ml_tree` |
| `tree.seed` | int | no | 20260819 | int >= 0 | `config.py`, `DEFAULT_TREE_SEED`, `validate()`; Snakefile, rule `ml_tree` |
| `tree.extra_args` | string | no | empty | any | Snakefile, rule `ml_tree`. Absent from the template. |
| `tree.binary` | string | no | first found of `iqtree3`, `iqtree2`, `iqtree` on PATH; if none is found the `ml_tree` rule stops when it runs, with a message naming the three names and `tree.binary` (a dry run still works) | any | Snakefile, configuration block (`IQTREE`). Absent from the template. |
| `tree.method` | | | not read | Defect list A. `tree.threads` was removed 2026-12-30 under DR-016 (nothing read it; a config that still sets it is ignored without a message). The Snakefile hardcodes `threads: 8` (Snakefile, rule `ml_tree`). The `drt_run` rule uses `threads: 2` and BEAST seed `1{rep}` (same rule). |

### temporal_signal

The section is optional only by being absent. `cfg.get("temporal_signal", {})` (`config.py`, `_finish()`) returns `None` for an explicit `temporal_signal: null`, and validate() then crashes with an AttributeError.

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `min_r_squared` | float | 0.10 | any | `gates.py`, `temporal()` (its `fallbacks` argument) |
| `min_span_years` | float | 5.0 | any | `gates.py`, `temporal()` (its `fallbacks` argument) |
| `permutations` | int | 1000 | any | `gates.py`, `temporal()` (its `fallbacks` argument) |
| `on_fail` | string | `stop` | stop, warn, or absent. An explicit `on_fail: null` passes validation (`config.py`, `_finish()`) but is a gate bypass: `targets.py`, `select_targets()` (called from `final_targets` in the Snakefile) reads `.get("on_fail", "stop")`, which returns `None` for an explicit null, and the filter there then treats a failing locus as passing, with no warning. Only an absent key gives `stop`. | `config.py`, `_finish()`; `targets.py`, `select_targets()` |
| `max_concentration`, `on_weak` | | | not read | Defect list A. `max_concentration` is unread, but `temporal.py` hardcodes 0.75 (`temporal.py`, `_CONCENTRATION_WEAK_ABOVE`, `assess()`): a concentration above 0.75 adds a note and downgrades the verdict from pass to weak, whatever the config says. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**

`on_fail: warn` sends a dataset with no demonstrated clock signal to BEAST. The filter is in `targets.py`, `select_targets()`; the warning is in `config.py`, `_finish()`. `targets.py`, `blocked_warning()` is the message printed when the gate blocks (the `stop` case), logged by `final_targets` in the Snakefile.

### beast

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `beast.clock_rate_prior` | float or null | no | null: centred on the measured RTT slope | in [1e-9, 1e-1] subs/site/yr | `config.py`, `_finish()`; `beastxml.py`, `resolve_clock_rate()` |
| `beast.clock_rate_source` | string | no | none | any. A set prior with no source warns. | `config.py`, `_finish()`; `beastxml.py`, `resolve_clock_rate()` |
| `beast.clock_model` | string | no | `relaxed_lognormal` | `strict` or `relaxed_lognormal`. Any other string is a config error from `validate()` (so `wildphylo config validate` and every step that loads the config stop), and `clock_blocks` in beastxml.py also raises ValueError. | `beast.py`, `_xml()` |
| `beast.tree_prior` | string | no | `coalescent_constant` | not validated. `coalescent_constant`, `coalescent_skyline`, `birth_death`; anything else raises ValueError (`beastxml.py`, `tree_prior_blocks()`). | `beast.py`, `_xml()`; `beastxml.py`, `tree_prior_blocks()` |
| `beast.chain_length` | int | no | 100000000 | any | `beast.py`, `_xml()` |
| `beast.n_chains` | int | no | 1 | any | validate() only (`config.py`, `_finish()`). The number of chains run is the number of `beast.seeds` (Snakefile, rule `convergence` and Snakefile, rule `mcc_tree`). |
| `beast.seeds` | list of int | V | none | at least `n_chains`, no duplicates | `config.py`, `_finish()`; `stepargs.py`, `seeds()`; Snakefile, rule `convergence`, Snakefile, rule `mcc_tree` |
| `beast.burnin_fraction` | float | S | gates 0.10; `mcc_tree` has none (KeyError) | fraction | Snakefile, rule `mcc_tree`; `gates.py`, `convergence()`, `trait_signal()`, `drt()` |
| `beast.min_ess` | int | no | 200 | any. Precedence is `order = (args.min_ess, config_min_ess) if args.build_dir else (config_min_ess, args.min_ess)` (`gates.py`, `convergence()`): with `--build-dir` an explicit CLI flag wins over the config, without it the config wins. The help text at `gates.py`, `add_arguments_convergence()` agrees. | `preflight.py`, `check_convergence()`; `gates.py`, `convergence()` |
| `beast.substitution_model` | string | no | HKY+G4, hardcoded | not read | Defect list A (`beastxml.py` states the key "was ignored") | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).

The `mcc_tree` burn-in is `int(burnin_fraction * 100)` (Snakefile, rule `mcc_tree`), which truncates: 0.29 gives 28, 0.07 gives 7. The gates use the float, so `mcc_tree` can summarise with a different burn-in than the one the gates tested. Use fractions that are exact in whole percent (0.10, 0.25).

`beast.discrete_trait`. Optional as a whole. Sub-keys are validated only when `enabled` is true (`config.py`, `_finish()`).

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `enabled` | bool | false | any | Snakefile, configuration block (`DTA`); `beast.py`, `_xml()` |
| `trait` | string | `host_group` in `config.py`, `_finish()` and `layout.py`, `from_config()`, but `host` in `beast.py`, `_discrete_trait()` and `auspice.py`, `dataset()` | a non-`host_group` value warns | See defect below |
| `symmetric` | bool | true | any | `beast.py`, `_discrete_trait()`; `config.py`, `_finish()` |
| `bssvs` | bool | true | any | `beast.py`, `_discrete_trait()` |
| `poisson_lambda` | number | none | any | `beast.py`, `_discrete_trait()`. Absent from the template. |
| `signal_gate` | bool | true | any. `signal_gate: null` turns the gate off silently: `config.py`, `_finish()` warns only on `is False`, while the Snakefile, configuration block (`TRAIT_SIGNAL`) treats any falsy value as off. | Snakefile, configuration block (`TRAIT_SIGNAL`); `config.py`, `_finish()` |
| `signal_permutations` | int | gate default | int >= 1; below 99 warns | `config.py`, `_finish()`; `gates.py`, `trait_signal()` |
| `on_no_signal` | string | `stop` | stop, warn, or absent | `config.py`, `_finish()`; `gates.py`, `trait_signal()` |

Defect: `beast.discrete_trait.trait` has two code defaults. A config that sets it is consistent. A config that omits it gets `host_group` in the layout and the validator and `host` in the BEAST XML builder and the Auspice step. The two stages can then disagree on the trait name. The template always sets it (template line 149), which hides the problem.

`beast.date_randomisation`. Required as a whole, not optional: Snakefile, rule `drt_summary` hard-indexes `replicates` at parse time regardless of `enabled`, so removing the section is a KeyError.

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `enabled` | bool | false | any | `targets.py`, `select_targets()`; `config.py`, `_finish()` |
| `replicates` | int | none | warns below 10 | Snakefile, rule `drt_summary`; `gates.py`, `_drt_logs()` |
| `on_fail` | string | `stop` | stop, warn, or absent. An explicit null also gives `stop` here (`gates.py`, `drt()`, `or "stop"`), unlike `temporal_signal.on_fail`. | `config.py`, `_finish()`; `gates.py`, `drt()` |
| `chain_length` | int | not read | see below | |

`date_randomisation.chain_length` is validated but, as far as the code shows, unused. `config.py`, `_finish()` warns when it is under a tenth of `beast.chain_length`, and the help text at `gates.py`, `assess_drt()` tells the user to raise it. beast.py builds each replicate XML from `args.chain` (the `drt` mapping, `beast.py`, `_xml()`), and `args.chain` is `beast.chain_length` (`beast.py`, `_xml()`). The Snakefile passes no chain length of its own. Conclusion from reading, not from a run: every replicate runs the full `beast.chain_length`. That changes the cost of the test by a factor of up to 5 for the template values (100,000,000 against 20,000,000 as the template implies) and contradicts the warning text. A test run of a replicate XML would settle it.

Two more facts about the test. Replicates use the same date policy as the real chain (`beast.py`, `_randomised_xml()`). The ESS threshold for the test is the `--min-ess` flag of the DRT gate, default 100 (`gates.py`, `assess_drt()`, `drt()`), not `beast.min_ess`.

### subsample

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `subsample.target_tips` | int | S | none | Snakefile, rule `subsample`; `beast.py`, `subsample()` |
| `subsample.year_bin` | int | S | 5 on the CLI | Snakefile, rule `subsample`; `beast.py`, `subsample()` |
| `subsample.seed` | int | S | `DEFAULT_SEED` on the CLI | Snakefile, rule `subsample`; `beast.py`, `subsample()` |
| `subsample.strata` | list | no | not read | Defect list A. The grid is fixed at clade by host group by year bin (`beast.py`, `stratified_sample()`). GLOSSARY.md states the same grid. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).

Defect, now fixed: the GLOSSARY entry for stratum read "host group x country x year bin", disagreeing with `beast.py`, `stratified_sample()` ("clade x host group x year bin"). GLOSSARY.md now carries the correction, notes that `subsample.strata` is unread, and has entries for the whole-genome locus and reservoir candidate.

### nextstrain

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `nextstrain.build_name` | string | S | none | Snakefile, configuration block (`_BUILD_NAME`). It names the Auspice dataset (GLOSSARY: dataset name) and never contains a date. |
| `nextstrain.title` | string | no | `cfg["id"]` | `auspice.py`, `dataset()` |
| `nextstrain.maintainer` | string | no | none | `auspice.py`, `dataset()` |
| `nextstrain.colour_by` | list | no | none | `auspice.py`, `dataset()`, with `color_by` accepted as an alias. The `color_by` alias is undocumented. |
| `nextstrain.geo_resolutions` | list | no | none | `auspice.py`, `dataset()` |
| `nextstrain.description` | string | no | generated from gate verdicts and provenance | `auspice.py`, `dataset()` |
| `nextstrain.acknowledgement` | string | no | the README's text under "Acknowledgement of originating and submitting laboratories" (`_DEFAULT_ACKNOWLEDGEMENT`) | auspice.py, end of the description (DR-021). It comes after the description and the gate verdicts, after a blank line. A blank value (empty, whitespace only, or null) counts as left out, so a build always carries an acknowledgement. A set value is used with its leading and trailing whitespace removed. A value that is not a string is a validation error (config.py). |
| `nextstrain.build_url` | string | no | none | `auspice.py`, `dataset()` |
| `nextstrain.update.min_new_accessions` | int | no | 1 | `publish.py`, `decide()` |
| `nextstrain.update.max_new_accessions` | int | no | 10**9 | `publish.py`, `decide()` |
| `nextstrain.update.alert_on_tmrca_shift_years` | float | no | 5.0 | `gates.py`, `compare()` (its `fallbacks` argument) |
| `nextstrain.update.alert_on_sequence_loss` | bool | no | true | `gates.py`, `compare()` (its `fallbacks` argument) |
| `nextstrain.update.schedule`, `nextstrain.update.keep_builds` | | | not read | Defect list A |

The defaults for the two `alert_on_*` keys are the fallbacks at `gates.py`, `compare()` (`max_tmrca_shift` 5.0 years, `alert_on_sequence_loss` true). The template matches.

## Cross-key constraints

1. `locus` against `loci`. Exactly one (`config.py`, `validate()`). `loci` is for a segmented pathogen (`config.py`, `REQUIRED_LOCUS`), but nothing stops an unsegmented config from using `loci`, which only warns (`config.py`, `validate()`).

2. The `loci` block is validated by a separate path. Everything from the duplicate-name check through `hosts.vector_policy` and per-locus clock priors sits inside `if loci is not None` and ends with `return _finish(...)` (`config.py`, `validate()`). A single-`locus` config never reaches the `vector_policy` check (the `references.assign_from` check was removed 2026-12-30 under DR-016). Conversely, the `coordinate_reference` checks run only for single-`locus` configs (`config.py`, `validate()`); a `loci` config gets none of them.

3. `segments.*` applies only when `loci` is set and `virus.segmented` is true (`config.py`, `validate()`). With `segmented: false` the settings are ignored in a workflow run. `curate.py`, `_curate()` reads `segments.isolate_key` always, but it has effect only when more than one locus is analysed (`curate.py`, `_curate()`). The Snakefile runs the congruence step only when `CONGRUENCE` holds: segmented, more than one locus, and `congruence_gate` on (Snakefile, configuration block, `CONGRUENCE`), so `collapse_support` and `reassortant_threshold` are not read with `segmented: false`.

4. `virus.segmented` true with a single `locus` is a warning (`config.py`, `validate()`). With one or two analysed `loci` it is a warning (`config.py`, `validate()`).

5. Removed 2026-12-16 (home#372): the `segments.concatenate: always` check in validate() is gone.

6. `whole_genome` per DR-013. Specified, not implemented. DR-013 says the validator's alias and CDS checks apply only to the named-feature form. The validator has no branch for it (see the locus section). `coordinate_reference` becomes the completeness reference, so `coordinate_reference.accession` would stop being optional in spirit; the validator still treats it as a warning.

7. `references.include_as_anchors`. When false, `references.table` is not opened. When true and the table is missing, `load_reference_anchors()` raises ValueError and curation stops (`curate.py`), and validate() says nothing. DR-014 is the decision record for fetching anchors deliberately.

8. `beast.discrete_trait.*` when `enabled` is false. Every sub-key is unchecked: a wrong `on_no_signal` or `signal_permutations` passes (`config.py`, `_finish()`). The state-count warning also needs a parsable host table (`config.py`, `_finish()`).

9. `beast.date_randomisation.*` when `enabled` is false. Sub-keys are unchecked (`config.py`, `_finish()`), except that the section and `replicates` must still exist for the Snakefile to parse (Snakefile, rule `drt_summary`).

10. `beast.clock_rate_prior` against `beast.clock_rate_source`. A prior with no source is a warning (`config.py`, `_finish()`). A null prior is also a warning (`config.py`, `_finish()`): the prior is then centred on the measured RTT slope, which is the recommended default for a new pathogen. A per-locus prior wins over the global one (`beastxml.py`, `resolve_clock_rate()`).

11. `beast.seeds` against `beast.n_chains`. Seeds must number at least `n_chains` (`config.py`, `_finish()`). Chains run equal the number of seeds, not `n_chains`, so a config with `n_chains: 2` and three seeds runs three chains.

12. `dates.min_year` below `dates.max_year` (`config.py`, `validate()`). Both bound the plausible collection year for the whole build.

## Defect list A: keys the template documents that the code never reads

Each is shown in `config/pathogen/_template.yaml` as a live setting. A user who edits one believes the analysis changed. It did not.

| Key | Template line | Note |
|---|---|---|
| `scientific_name` | 16 | |
| `locus.product` | 34 | curate.py reads a feature's product qualifier from GenBank, not this key |
| `locus.coordinate_reference.strain` | 51 | |
| `locus.coordinate_reference.lineage` | 52 | |
| `exclude.lab_passaged` | 88 | GLOSSARY defines "lab passaged" as excluded when this is true. Nothing excludes. Highest risk. |
| `references.expected_lineages` | 97 | |
| `alignment.aligner` | 100 | MAFFT is hardcoded |
| `alignment.trim` | 102 | |
| `tree.method` | 108 | IQ-TREE is hardcoded |
| `tree.threads` | 112 | Removed 2026-12-30 under DR-016. Snakefile, rule `ml_tree` sets `threads: 8` |
| `temporal_signal.max_concentration` | 128 | concentration is computed and reported, never thresholded from config | Removed 2026-12-15 (DR-016).
| `temporal_signal.on_weak` | 130 | `targets.py`, `select_targets()` branches on the verdict and `on_fail` only | Removed 2026-12-15 (DR-016).
| `beast.substitution_model` | 140 | HKY+G4 hardcoded. Highest risk. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).
| `subsample.strata` | 174 | grid fixed in `beast.py`, `stratified_sample()`. Highest risk. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).
| `segments.exclude_reassortants_from_dta` | 73 | in a commented block. Highest risk. |
| `nextstrain.update.schedule` | 183 | |
| `nextstrain.update.keep_builds` | 184 | |

That is seventeen keys. The audit summary said about 14; its own itemised list has seventeen, and this table follows the list. One further key is read only by validate() and changes nothing: `hosts.vector_policy`. (The `exclude` value of `imprecise_date_policy` is now an error, DR-022; `references.assign_from` was removed, DR-016; `locus.coordinate_reference.accession` is read by `auspice entropy`.)

Keys read only by validate() and by nothing downstream:

| Key | Reader |
|---|---|
| `beast.n_chains` | `config.py`, `_finish()`. The gates use the count of chain files (`gates.py`, `convergence()`). |
| `locus.coordinate_reference.cds` | `config.py`, `validate()` |
| `hosts.reservoir_candidates` | Removed 2026-12-30 under DR-016; the check at `config.py`, `validate()` is gone |
| `hosts.vector_policy` | `config.py`, `validate()` |
| `references.assign_from` | Removed 2026-12-30 under DR-016; the check at `config.py`, `validate()` is gone |
| `hosts.min_group_size`, `hosts.dta_other` (pipeline-wise) | Not validate()-only: `preflight.py`, `check_trait_states()` is called from `beast.py`, `_xml()`; `dta_other` also feeds validate()'s printed state count (`config.py`, `_finish()`) and the pooling in `beast xml` and `gates trait-signal` |
| `segments.concatenate` (values `never`, `if_congruent`) | `config.py`, `validate()` | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**

The coordinate-reference warning (`config.py`, `validate()`) says annotation positions "will fall back to alignment columns" when the accession is unset. No config read implements either branch. The auspice rule passes no `--reference` (Snakefile, rule `auspice`), so `pick_coordinate_reference` (`auspice.py`, `pick_coordinate_reference()`) picks the least-gapped sequence of the alignment. `coordinate_reference.accession` is never used to choose it, so setting it changes nothing, and annotation uses an arbitrary alignment member, not alignment columns. The warning is misleading in both directions. Fixed 2026-12-30 (wildphylo#15, home#582): `pick_coordinate_reference` takes the configured accession when it is in the alignment, and the warning now says the least-gapped sequence is used when the key is unset. The auspice rule still passes no `--reference`; `auspice entropy` reads the accession from `--config`.

`locus_opt` (Snakefile, function `locus_opt`) is a helper that falls back from a locus key to `dates` then `beast`. It is defined and never called (grep of the Snakefile). Per-locus fallback is done in Python (`beast.py`, `_xml()`, `beastxml.py`, `resolve_clock_rate()`) instead.

## Defect list B: keys the code reads that the template never mentions

A config built from the template cannot express these, and the template cannot be used to write a segmented config.

| Key | Reader |
|---|---|
| `virus.segmented` | `config.py`, `validate()`; Snakefile, configuration block (`SEGMENTED`) |
| `virus.reassortment_expected` | Removed 2026-12-30 (DR-016, home#586); never read since 2026-12-16 (check removed) |
| `virus.expected_rate_range` | `preflight.py`, `check_clock_prior()` |
| `loci` (the whole list form) and `analyse`, `segment`, per-locus `aliases`, `clock_rate_prior`, `clock_rate_source`, `imprecise_date_policy` | `config.py`, `validate()`; `curate.py`, `extract_locus()`; `beastxml.py`, `resolve_clock_rate()` |
| `hosts.dta_states` | `config.py`, `_finish()`; `beast.py`, `_discrete_trait()`; `auspice.py`, `dataset()`; `gates.py`, `trait_signal()` (the mentions in `traitsignal.py`, a docstring and an error message, are not reads) |
| `hosts.dta_other` | `config.py`, `_finish()`; `beast.py`, `_discrete_trait()`; `gates.py`, `trait_signal()`; `preflight.py`, `check_trait_states()` (called from `beast.py`, `_xml()`) |
| `hosts.vector_policy` | `config.py`, `validate()` |
| `references.assign_from` | Removed 2026-12-30 under DR-016; the check at `config.py`, `validate()` is gone |
| `tree.binary`, `tree.extra_args` | Snakefile, configuration block (`IQTREE`), Snakefile, rule `ml_tree` |
| `beast.discrete_trait.poisson_lambda` | `beast.py`, `_discrete_trait()` |
| `nextstrain.build_url`, `nextstrain.description`, `nextstrain.color_by` | `auspice.py`, `dataset()` |
| `nextstrain.update.min_new_accessions`, `max_new_accessions` | `publish.py`, `decide()`; `preflight.py`, `check_fetch()` |
| `accept_unreviewed`, `build_date` (Snakemake-level) | Snakefile, rule `review_gate`, Snakefile, configuration block (`BUILD`) |

Only the shipped configs use some of them (`btv.yaml` lines 20, 168, 178, 199; `cdv-smoke.yaml` lines 4, 58, 64, cited from the audit and not re-read here). `nextstrain.colour_by` is read, so it is not unread. Its alias `color_by` is the undocumented one.

## What validation does and does not catch

Mechanics. `validate()` returns `(errors, warnings)`, both lists of strings (`config.py`, `validate()`). Errors raise `ConfigError` and block the run. Warnings are stored in `_warnings` and do not. `wildphylo config validate` (and `python -m wildphylo.config`) prints them. `--strict` counts every warning as a failure (`config.py`, `_run_cli()`). The command skips any file whose name starts with `_` (`config.py`, `main()`), so the template is never validated, and drift between it and the code is not caught in CI.

### Errors

| Condition | Line |
|---|---|
| missing required section or locus choice, or both `locus` and `loci` | 98-105 |
| `fetch.taxid` not a positive int | 112 |
| `fetch.max_records` not an int >= 1 (bool rejected) | 117 |
| `dates.min_year` not an int; `min_year` >= `max_year` | 130, 137 |
| bad `imprecise_date_policy`, global or per locus | 140, 231 |
| `tree.fast` not bool; `tree.seed` not a non-negative int | 147, 153 |
| `loci` not a non-empty list; duplicate locus names; no locus with `analyse: true` | 161, 165, 168 |
| per-locus clock prior not a number or outside [1e-9, 1e-1] | 217, 222 |
| `references.assign_from` not a locus name | removed 2026-12-30 under DR-016 |
| bad `hosts.vector_policy` | 245 |
| no aliases | 254, 270 |
| `coordinate_reference.cds` span not a multiple of 3, or not an int pair | 280, 293 |
| `hosts.table` unparsable or missing | 320, 322 |
| `beast.clock_rate_prior` not a number or out of range | 354, 358 |
| `beast.seeds` shorter than `n_chains`, or with duplicates | 382, 387 |
| `on_no_signal`, `signal_permutations`, DRT `on_fail`, `temporal_signal.on_fail` out of range | 436, 440, 469, 495 |

### Warnings

`fetch.max_records` set (119). `min_year` under 1800 (132). `loci` without `segmented` (170). One or two analysed segments on a segmented pathogen (179, 185). Congruence gate off (204). Locus clock prior with no source (226). `vector_policy: state` (247). Segmented with a single `locus` (261). CDS span against `expected_length` (288). No coordinate reference accession (295). Host table audit findings, including shadowed rules (318). `wild_groups`, `reservoir_candidates` or `dta_states` naming a group no rule produces (325-345). `clock_rate_prior` with no source (363). Null clock prior (369). `n_chains` under 2 (376). Non-`host_group` trait (393). Unmapped host groups (408). `dta_states` unset (415). The state and rate count (424). Fewer than 99 permutations (444). `signal_gate: false` (451). `on_no_signal: warn` (458). DRT replicates under 10 or a short DRT chain (472, 484). Temporal `on_fail: warn` (497).

`--strict` cannot pass for two common configs. The state and rate count at `config.py`, `_finish()` is emitted for every config with the discrete trait enabled and a parsable host table, and the null clock prior warning at `config.py`, `_finish()` is emitted for the template's recommended default. A `--strict` run therefore fails every config that follows the template's own advice.

### Configs that validate and are still wrong

1. A clock prior copied from another virus. validate() checks only that the rate lies in [1e-9, 1e-1] and warns if no `clock_rate_source` is set, so it passes validation. It does not pass the build silently: `beast.py`, `_xml()` calls `check_clock_prior` before writing the XML, and `preflight.py`, `check_clock_prior()` raises an error and refuses to write the XML when the prior is more than 10 times or less than 0.1 times the measured root-to-tip slope. Between 3x and 10x it warns (`preflight.py`, `check_clock_prior()`). The remaining gap is a wrong prior within 3x of the slope, and the `virus.expected_rate_range` check, which runs only when that key is set and the prior is non-null (`preflight.py`, `check_clock_prior()`).
2. A host table whose specific patterns are shadowed by general ones. `audit_host_table` reports this as a warning (`config.py`, `_finish()`). A run is not stopped by it, and hosts matched by the general rule are assigned the wrong host group.
3. A capped fetch published as an analysis. `fetch.max_records` yields a warning only (`config.py`, `validate()`). It is flagged, not refused. `publish.py`, `load_configs()` skips any config with a truthy `fetch.max_records` in the scheduled rebuild (not when an explicit `only` id is given). `fetch.py`, `_download()` logs the cap and skips the comparison with the previous build. `provenance.json` records `config_warnings` (Snakefile, rule `provenance`), which include the max_records warning.
4. An empty `hosts.wild_groups`, which is what the template ships. It means empty: no host group counts as wildlife and the wild-first prioritisation does nothing. validate() warns (`config.py`, `validate()`); an absent key is a usage error in `beast.py`, `subsample()` (DR-015).
5. A mistyped `exclude.vaccine_patterns_file`. No vaccine strain is excluded (`curate.py`, `load_vaccine_patterns()`).
6. An edited unread key. Changing `substitution_model`, `strata`, `lab_passaged`, `exclude_reassortants_from_dta` or `max_concentration` changes nothing and warns of nothing.
7. A `tree_prior` typo passes validation and raises ValueError at XML generation (`beastxml.py`, `tree_prior_blocks()`), after fetch, curation, alignment, the tree and the temporal gate have run. A `clock_model` typo is now a validation error (home#376).
8. A `dta_states` mapping that collapses distinct hosts, or an unset one that leaves one state per group. The first is a modelling choice validation cannot judge; the second is warned (`config.py`, `_finish()`).
9. A trait name omitted from a config with the trait enabled. Stages disagree on `host` and `host_group` (see the defect under `beast.discrete_trait`).
10. A DRT chain length believed to be short. It is not applied (see the defect under `beast.date_randomisation`).
11. `temporal_signal.on_fail: null`. Passes validation and lets a failing locus go on to BEAST with no warning (`targets.py`, `select_targets()`). A gate bypass.
12. `hosts.vector_policy`. Validated, then ignored. (`references.assign_from` was removed 2026-12-30 under DR-016, and `imprecise_date_policy: exclude` is refused since DR-022.)
13. A `burnin_fraction` that is not a whole percent (0.29 gives 28 in `mcc_tree`, Snakefile, rule `mcc_tree`).
14. Null sections. `hosts.wild_groups: null` and `temporal_signal: null` were crashes in validate(); both are now reported as errors. A 3-element `coordinate_reference.cds` is silently ignored (`config.py`, `validate()`). `dates.max_year: 0` is unset to validate() (`config.py`, `validate()` uses `or`) but 0 to curate (`curate.py`, `_curate()`, `dates.py`, `parse_collection_date()` tests `is None`).

## Worked minimal config

A single-locus, non-segmented pathogen. This file was validated with `python -m wildphylo.config` (valid, two warnings) and dry-run with `snakemake -n` (DAG builds through `temporal_gate`; the BEAST and Auspice jobs are behind checkpoints and are not shown by a dry run). It was not run on real data. `taxid` 11287 and the host table are placeholders: replace both.

```yaml
id: myvirus
name: My virus
fetch:
  taxid: 11287
locus:
  name: GENE
  aliases: [GENE, "gene name"]
dates:
  min_year: 1950
hosts:
  table: config/host_groups.tsv
tree:
  model: MFP
beast:
  seeds: [12345, 54321]
  n_chains: 2
  burnin_fraction: 0.10
  date_randomisation:
    enabled: false
    replicates: 20
alignment:
  mafft_args: "--auto --reorder"
subsample:
  target_tips: 400
  year_bin: 5
  seed: 12345
nextstrain:
  build_name: myvirus
```

Warnings it produces: no `coordinate_reference.accession` (`config.py`, `validate()`), and a null clock prior (`config.py`, `_finish()`).

What each key does:

| Key | Effect |
|---|---|
| `id` | Names `builds/myvirus/<YYYYMMDD>/`. |
| `name` | Display name in CLI output and logs. |
| `fetch.taxid` | The Entrez query is `txid11287[Organism:exp] AND 200:50000[Sequence Length]`; the length bounds are the code defaults. |
| `locus.name` | The `{locus}` wildcard in every output path. |
| `locus.aliases` | The spellings GenBank uses for the gene. A gene the extractor cannot name becomes a record it cannot use, which is the commonest silent data loss. |
| `dates.min_year` | The earliest plausible collection year. `max_year` defaults to next year. |
| `hosts.table` | Maps host strings to host groups. Without wild groups set, the CDV carnivore fallback applies to subsampling. |
| `tree.model` | The IQ-TREE `-m` argument. `MFP` is model selection. |
| `beast.seeds` and `n_chains` | One BEAST chain per seed. Two seeds is the smallest set that lets the convergence gate compare chains. |
| `beast.burnin_fraction` | Needed by the `mcc_tree` rule; absent, the dry run passes, the gates use 0.10, and `mcc_tree` fails after the chains have run. Truncated to whole percent (Snakefile, rule `mcc_tree`). |
| `beast.date_randomisation.replicates` | The section and this key are needed to parse the Snakefile even with the test disabled. Set `enabled: true` to run it. |
| `alignment.mafft_args` | The MAFFT arguments. |
| `subsample.*` | Target tips, year bin width and seed for the stratified subset sent to BEAST. |
| `nextstrain.build_name` | The Auspice dataset name, and so the URL. |

Template against code: besides the two differences recorded above (`imprecise_date_policy` and `max_gap_fraction`; the `fetch.min_length` difference was settled by DR-023), `max_ambiguity_fraction` 0.05 and `min_identity` 0.80 match the code.

What the minimal config leaves on by default: the discrete trait is off (`enabled` absent), the date-randomisation test is off, the temporal gate stops on failure, tree search is full (not `-fast`), the date policy is `midpoint`, the clock prior is centred on the measured slope, and `tree.ufboot` and `tree.alrt` are omitted, so no branch support is computed. For a real analysis add `tree.ufboot`, `tree.alrt`, `hosts.wild_groups`, `locus.expected_length` and a `coordinate_reference`, and decide `dates.imprecise_date_policy` explicitly.

## Open questions

1. Do replicate chains run at `beast.chain_length`? Needs a test of one replicate XML.

Answered from the code since the first draft: a capped fetch is flagged, not refused (see "Configs that validate", item 3); `min_usable_length` has three defaults on three distinct paths (locus section); the Auspice step picks the least-gapped alignment sequence and ignores the accession (Defect list A); the two `alert_on_*` defaults are 5.0 years and true (nextstrain section).
