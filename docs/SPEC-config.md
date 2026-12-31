# SPEC: the pathogen config contract

Status: draft, written from the code on 2026-12-14. The code is the fact. Where `config/pathogen/_template.yaml` or a docstring disagrees with the code, this document says what the code does and records the disagreement as a defect.

Evidence standard. Every key below was traced to the module that reads it, with `file:line`. "Not read" means a grep over `src/wildphylo` found no read of the key outside `config.py`, which only validates. Grep does not see a read through an unusual variable name, so "not read" carries that limit. The statements about which keys the Snakefile requires were tested by dry runs of a minimal config (see "Worked minimal config").

Terms follow `GLOSSARY.md`. The glossary has no term for a key that is accepted but never read, so this document says "unread key". It also has no term for the Snakefile's own config reads (`build_date`, `accept_unreviewed`) or for `whole_genome`; they are named by their key.

## What the contract is

A pathogen config is the complete description of one analysis. Code holds nothing pathogen-specific (CLAUDE.md, Rules), so every taxon, length bound, host list, date bound, prior and publication field comes from this file or from a file it points to (`hosts.table`, `exclude.vaccine_patterns_file`, `references.table`).

Three things this contract does not promise:

1. A config that passes `wildphylo config validate` is not thereby a config that will run. `validate()` requires seven sections; the Snakefile hard-indexes three more and a further set of keys (see "What must be present").
2. A config that runs is not thereby a config that gives a usable result. Several scientific errors are warnings, and several are not detected at all (see "Configs that validate and are still wrong").
3. A key in the template is not thereby a key that does anything. Seventeen template keys are unread (see "Defect list A").

Loading. `config.load()` (config.py:42) parses the YAML, adds `_path`, calls `validate()`, raises `ConfigError` listing every error, and otherwise stores the warnings in `cfg["_warnings"]` (config.py:49-54). The Snakefile does not call `load()`. Snakemake's `--configfile` loads the YAML itself, so the Snakefile sets `config["_path"]` from `workflow.configfiles[0]` (Snakefile:39), calls `cfgmod.validate(config)` (Snakefile:41), raises `WorkflowError` on errors (:43) and logs warnings to the Snakemake logger (:45-46). It never sets `_warnings`; the provenance rule records the module-level `warnings` list (Snakefile:626). `_path` and `_warnings` are injected by code and must not appear in a config file.

Paths. A relative path in a config (`hosts.table`, `references.table`, `exclude.vaccine_patterns_file`) resolves through `resolve_path` (config.py:57): absolute as given, else relative to the working directory, else relative to each ancestor of the config file, nearest first. `exclude.vaccine_patterns_file` is read through `resolve_path` in `_curate`. A limit remains for `hosts.table` in a Snakemake run: the curate rule takes the raw value as a Snakemake input (`config["hosts"]["table"]`, Snakefile:245), so a relative `hosts.table` that `resolve_path` would find through a config-file ancestor can still be a missing input when the working directory is not the repo root. Read from the code, not reproduced in a run. Run Snakemake from the repo root, or use absolute paths.

## What must be present

Three layers, from weakest to strongest.

Layer 1, enforced by `validate()` (config.py:24-27, :98-105). Top-level keys `id`, `name`, `fetch`, `dates`, `hosts`, `tree`, `beast`, and exactly one of `locus` or `loci`. If any is missing, `validate()` returns at once (config.py:106-107) and checks nothing else.

Layer 2, enforced by `validate()` one level down. `fetch.taxid` positive integer (:111). `dates.min_year` integer (:129). `hosts.table` names a parsable file (:320-322). `beast.seeds` has at least `beast.n_chains` distinct entries, where `n_chains` defaults to 1 (:380-387), so `beast.seeds` must have at least one entry. `locus.aliases`, or `aliases` on every entry of `loci`, non-empty (:254, :269).

Layer 3, required by the Snakefile and not by `validate()`. A config missing any of these passes validation and dies with a bare `KeyError` when Snakemake builds the DAG, before any download:

| Key | Snakefile line | Failure |
|---|---|---|
| `nextstrain.build_name` | 90, 184 | KeyError at parse |
| `locus.name` (single `locus` config) | 87 | KeyError at parse if `validate()` is skipped. `validate()` now reports a missing, empty or non-string `locus.name`, and the same for each `loci[i].name`, as an error (wildphylo#15). |
| `alignment.mafft_args` | 289 | KeyError at parse if `alignment` is absent, or present with other keys but not this one. TypeError only if `alignment:` is null or empty (`None` is not subscriptable). |
| `tree.model` | 312 | KeyError at parse |
| `subsample.target_tips`, `subsample.seed`, `subsample.year_bin` | 403-405 | KeyError at parse |
| `beast.date_randomisation` (the section) and its `replicates` | 556 | KeyError at parse, even when `date_randomisation.enabled` is false. Snakefile:556 hard-indexes `config["beast"]["date_randomisation"]["replicates"]`, so deleting the whole section fails too. The section is required. |
| `beast.burnin_fraction` | 520 | Not a parse failure. The lookup is inside a lambda (Snakefile:520) and a dry run passes without it. The convergence, trait-signal and date-randomisation gates fall back to 0.10 when it is absent (gates.py:711, :916, :1374), so only the `mcc_tree` rule fails, after every BEAST chain and the convergence gate have run. |

Verification: each parse-time row was produced by deleting that key from a validating config and running `snakemake -n`. The `burnin_fraction` row was produced the same way and the dry run succeeded.

Defect: the effective required set is the union of the three layers and is written nowhere else. The template comment at lines 7-8 says the dry run "validates the config and will tell you what is wrong before anything downloads". That is true for layer 1 and 2 only.

## Section reference

Column meaning. Required: "V" validate() enforces it, "S" the Snakefile indexes it, "no" optional. Default: what the code uses when the key is absent, or "none" when absence is an error or the feature turns off. The template column notes only where the template value differs from the code default.

### Top level

| Key | Type | Required | Default | Read by |
|---|---|---|---|---|
| `id` | string | V | none | Snakefile:48 (names `builds/<id>/`), layout.py:51 and :63, curate.py (log), auspice.py:460 (title fallback) |
| `name` | string | V | none | `config.py` CLI output (:552), curate.py log |
| `scientific_name` | string | no | not read | Defect list A |
| `virus` | mapping | no | absent means `segmented: false` | config.py:156, :191; Snakefile:123; preflight.py:247. Absent from the template (Defect list B) |
| `build_date` | `YYYYMMDD` string | no | today | Snakefile:55-56, passed as `--config build_date=`. Not a file key by convention (GLOSSARY: build date). |
| `accept_unreviewed` | bool | no | false | Snakefile:267. Passes `--accept-unreviewed` to the review gate. Absent from the template. |

`virus` keys:

| Key | Type | Default | Effect |
|---|---|---|---|
| `virus.segmented` | bool | false | Turns on the segment checks in validate() (config.py:176-207), the congruence gate (Snakefile:123-125) and the isolate key. Only meaningful with `loci`. |
| `virus.reassortment_expected` | bool | false | Read by no code since the concatenate check was dropped (DR-016, home#372, 2026-12-16). btv.yaml still sets it. |
| `virus.expected_rate_range` | `[lo, hi]` | none | Read at preflight.py:247 and applied at :269, only when `beast.clock_rate_prior` is non-null (a null prior returns early at :258). A prior outside the range is a warning, not an error. |

### fetch

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `fetch.taxid` | int | V | none | positive int | config.py:111; fetch.py:42 (`txid<N>[Organism:exp]`) |
| `fetch.query_filter` | string | no | none | a boolean fragment. A value starting `AND `, `NOT ` or `OR ` is appended as is, anything else is joined with AND | fetch.py:43-48 |
| `fetch.min_length` | int | no | 200 | any | fetch.py:40 |
| `fetch.max_length` | int | no | 50000 | any | fetch.py:41 |
| `fetch.batch_size` | int | no | 200 | any | fetch.py:290 |
| `fetch.max_records` | int | no | no cap | int >= 1, not bool | config.py:113-123. Always warns when set. |

Defect: the template sets `min_length: 300` (template line 23); the code default is 200. A config that omits the key does not get what the template shows.

`fetch.max_records` makes a capped fetch (GLOSSARY): a smoke dataset, never an analysis.

### locus and loci

Exactly one of `locus` (mapping, unsegmented) or `loci` (non-empty list, segmented). Both is an error (config.py:102-105).

Keys of `locus`, and of each entry of `loci`:

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `name` | string | S | none | unique across `loci` (config.py:164) | Snakefile:84-88; becomes the `{locus}` wildcard |
| `aliases` | list of strings | V | none | at least one | config.py:254, :269; curate.py:115 |
| `expected_length` | int | no | none | any | curate.py:127, :158, :482, :661; config.py:286 |
| `min_usable_length` | int | no | 300 at curate.py:177 and :507, but 0 at :159 | any | curate.py:159, :177, :507 |
| `length_tolerance` | float | no | 0.15 | any | curate.py:161 |
| `annotation_overlength_tolerance` | float | no | 0.02 | any | curate.py:142 |
| `coordinate_reference.accession` | string or null | no | null | any | Warns when unset (config.py:294-299). `wildphylo auspice entropy` uses it as the coordinate reference when a sequence with that accession, with or without its version, is in the alignment; otherwise it logs a warning naming the accession and uses the least-gapped sequence. An explicit `--reference` wins; `--auto-reference` ignores it. With `loci`, the entry named by `--locus` is read (wildphylo#15, home#582). |
| `coordinate_reference.cds` | `[start, end]` | no | null | two ints, span a multiple of 3 | validate() only (config.py:274-293). Error if the span is not a multiple of 3 or the pair is not integers. A list of any other length (for example three elements) is silently ignored (config.py:276, `len(cds) == 2`). |
| `product`, `coordinate_reference.strain`, `coordinate_reference.lineage` | string | no | not read | Defect list A |

Defect in the code: `min_usable_length` has two defaults. curate.py:177 and :507 use 300 and curate.py:159 uses 0. The three sites sit on distinct paths. curate.py:159 is the annotation-extraction branch, reached only inside `if expected:`; with the default 0 the `_too_short` tag can never fire. curate.py:177 is the description plus length-heuristic fallback. curate.py:507 is the post-extraction short-record flag, applied to every config. With several loci a record is excluded only when none of its loci is within bounds; otherwise the out-of-bounds sequence is dropped from that locus's FASTA alone. A config that omits the key therefore gets no too-short annotation tag but does get the 300-nt exclusion.

Two more hardcoded length rules in curate.py. The `needs_review` flag `length_implausible` uses a fixed 1.15 times `expected_length` cap (curate.py:515), independent of `length_tolerance` and `annotation_overlength_tolerance`. It and the short-record flag (:507-517) apply to every config, with the multi-locus rule above.

Keys that `validate()` checks only on an entry of `loci`. The code also reads `segment`, `clock_rate_prior`, `clock_rate_source` and `imprecise_date_policy` from a single `locus` block (curate.loci_of returns `dict(cfg["locus"])`, curate.py:253; beast._locus_config does the same, beast.py:987; beast.py:1132 and beastxml.py:37-40 then read them), but validate() does not check them there (config.py:209-234 is in the `loci` branch), so a bad prior or policy on a single `locus` is accepted unchecked:

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `analyse` | bool | false | at least one entry must be true (config.py:166-168) | config.py:166; Snakefile:84; stepargs.py:100; curate.py:252 |
| `segment` | string | none | matched against the record's segment qualifier | curate.py:150 |
| `clock_rate_prior` | float | falls back to `beast.clock_rate_prior` | in [1e-9, 1e-1] (checked on `loci` only) | config.py:211-224; beastxml.py:37-40 |
| `clock_rate_source` | string | none | any | config.py:225; beastxml.py:40 |
| `imprecise_date_policy` | string | falls back to `dates.imprecise_date_policy` | midpoint, interval. `exclude` is an error (DR-022). Only `interval` is acted on; see the dates section. | config.py:229-234; beast.py:1132 |

`whole_genome`. DR-013 (accepted) declares `locus.whole_genome: true`: `aliases` is then not required, extraction looks for no named feature, and records are filtered on nucleotide completeness against `coordinate_reference`. No such key is read anywhere in `src/wildphylo` or `tests` (grep). Today `locus.aliases` is required unconditionally (config.py:269), so a whole-genome config that follows DR-013 fails validation. The decision is recorded and the implementation is not. Until it is, a whole-genome build has to supply aliases it does not need, which is the misstatement DR-013 was written to avoid.

### dates

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `dates.min_year` | int | V | none | int, less than `max_year`; below 1800 warns | config.py:127-137; curate.py:374 |
| `dates.max_year` | int or null | no | current year plus 1 | int | config.py:128; dates.py:108-109 (called from curate.py:375, 388) |
| `dates.imprecise_date_policy` | string | no | `midpoint` | midpoint, interval; `exclude` is a validation error (DR-022) | config.py:138-142; beast.py:1133; preflight.py:330 |

`exclude` is refused by validate(), at the top level and per locus, since 2026-12-30 (DR-022): nothing excludes tips, so it behaved as `midpoint`. The error names `midpoint` and `interval`. Only `interval` changes behaviour (beastxml.py:200, beast.py:1233). Under `interval`, `beast xml` exits 1 before writing any file when a tip would get a fixed date although it is not day-precise (DR-020): no or unreadable metadata, or a tip missing from it, or a tip that is not day-precision with blank or zero `date_uncertainty_years`. The date-randomisation replicates always use `date_policy="midpoint"` (beast.py:1080) whatever this key says, so when the real chain uses `interval` the date-randomisation test runs a different model.

Defect: the template sets `imprecise_date_policy: interval` (template line 61); the code default is `midpoint`. Omitting the key changes how every tip date is treated.

A correction to the audit this spec was built from: that audit said an absent `max_year` is unbounded in curate. It is not. curate.py passes `None` and `parse_collection_date` replaces it with the current year plus 1 (dates.py:108-109). Validation and curation agree.

### segments

Read only when `loci` is set. In validate() the checks run only when `virus.segmented` is also true (config.py:176-207); with `loci` and `segmented: false` the section is parsed but only a warning is issued (config.py:169-174). Absent from the template except as a commented block (template lines 63-73).

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `segments.congruence_gate` | bool | true | any | config.py:203; Snakefile:125 |
| `segments.collapse_support` | number | 70.0 | any. A negative number disables collapsing (gates.py:318, :392). Compared with the node's support; for a combined support label (`SH-aLRT/UFboot`) that is the UFboot value (DR-019). | gates.py:362; segments.py:180 |
| `segments.reassortant_threshold` | number | 0.6 | any | gates.py:363; segments.py:184 |
| `segments.isolate_key` | string | `isolate` | any | curate.py:558. Has effect only when more than one locus is analysed (`use_isolate = len(loci) > 1`, curate.py:559). |
| `segments.concatenate` | string | none | template says never, if_congruent, always | config.py:190 only. Only `always` is acted on, and only to raise an error (with `reassortment_expected`) or a warning. `never` and `if_congruent` change nothing. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**
| `segments.exclude_reassortants_from_dta` | bool | not read | Defect list A |

### hosts

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `hosts.table` | path | V | none | a file `load_host_table` parses | config.py:310-322; curate.py:361; Snakefile:245 |
| `hosts.wild_groups` | list of host groups | no | the CDV carnivore set (see below) | groups the table produces; others warn. `wild_groups: null` is a validation error ("hosts.wild_groups is null; give it a list or remove the key"); an empty list is a warning. Write `[]` or omit the key. | beast.py:129-141, :419-425 |
| `hosts.reservoir_candidates` | | | removed 2026-12-30 under DR-016 | Nothing read it. A config that still sets it is ignored without a message. | |
| `hosts.min_group_size` | int | no | 5 | any | preflight.py:194, inside `check_trait_states`, which no pipeline code calls (see below). Dead in a build. |
| `hosts.dta_states` | mapping group to state | no | each host group is its own state | keys the table does not produce warn. A host group absent from the map is pooled into `hosts.dta_other` when that names a state; when it is null `beast xml` refuses (beast.py:1010-1027), and `gates trait-signal` prunes those tips. | config.py:340-345, :400; beast.py:1009; auspice.py:365; gates.py:964. preflight.py:161 is in the uncalled `check_trait_states`. |
| `hosts.dta_other` | string | no | unmapped host groups become `?` (ambiguous) | any. `beast xml` and `gates trait-signal` both pool unmapped host groups into it (beast.py:1010-1027, gates.py trait_signal). | config.py:403 (the validator's printed state count only); preflight.py:162 (uncalled) |
| `hosts.vector_policy` | string | no | none | exclude, state, annotate | config.py:243-251, only for `loci` configs. validate() only: `exclude` and `annotate` change nothing downstream. Unread key, high risk. |

Defect, silent: `wild_groups` falls back to `DEFAULT_WILD_GROUPS`, a hardcoded CDV carnivore set, whenever the configured value is empty or absent (beast.py:419-425 tests `if configured:`). The template ships `wild_groups: []` (template line 82). A template-derived config for a ruminant pathogen therefore classifies wildlife by a carnivore list. This contradicts the CLAUDE.md rule that nothing pathogen-specific lives in code, and the comment at beast.py:129-131 says the set means nothing for other pathogens. Neither validate() nor a warning catches it.

`hosts.dta_states` sets the number of trait states and so the number of transition rates BEAST estimates. `hosts.dta_other` adds one: `beast xml` pools unmapped host groups into that state (beast.py:1010-1027), and `gates trait-signal` tests the same pooled state. `preflight.check_trait_states` (preflight.py:151) has no caller in `src/` (only tests/test_preflight.py), so the min_group_size and dta_other checks there never run in a build. Both keys are absent from the template. A config made from the template triggers the "dta_states is unset" warning (config.py:415) as soon as the discrete trait is enabled.

`hosts.table` is a TSV of `pattern`, `canonical_name`, `functional_group`; patterns match on word boundaries, `/slashes/` mark a regex, specific patterns must precede general ones (template lines 76-80). `audit_host_table` reports shadowed rules as warnings (config.py:318).

### exclude

| Key | Type | Default | Read by |
|---|---|---|---|
| `exclude.vaccine_patterns_file` | path | no exclusion | curate.py:397 |
| `exclude.lab_passaged` | bool | not read | Defect list A |

Defect, silent: `load_vaccine_patterns` returns an empty list when the path is unset or the file does not exist (curate.py:189-192). A mistyped path means no vaccine strain is excluded, with no warning from validate() or the loader.

### references

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `references.include_as_anchors` | bool | false | any | curate.py:216 |
| `references.table` | path or null | none | TSV of anchors | curate.py:220-226. Read only when `include_as_anchors` is true. A missing file with the flag on is a log warning, not a validate() error. |
| `references.assign_from` | | | removed 2026-12-30 under DR-016 | Nothing read it. A config that still sets it is ignored without a message. |
| `references.expected_lineages` | list | not read | Defect list A |

With `include_as_anchors: false`, `references.table` is never opened (curate.py:216 returns `{}`). Anchors are the lineage references admitted to the alignment and tree and excluded from the clock, the subsample and the trait analysis (curate.py:205-213).

### alignment

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `alignment.mafft_args` | string | S | none | Snakefile:289 |
| `alignment.max_gap_fraction` | float | no | 0.5 | align.py:30, :364 |
| `alignment.min_identity_to_consensus` | float | no | 0.80 | align.py:31, :365 |
| `alignment.max_ambiguity_fraction` | float | no | 0.05 | align.py:32, :366 |
| `alignment.aligner`, `alignment.trim` | | | not read | Defect list A |

The Snakefile hardcodes `threads: 4` for the MAFFT rule (Snakefile:290).

Defect: the template sets `max_gap_fraction: 0.60` (template line 103); the code default is 0.5. Config values win when present (align.py:355-368), and a config that cannot be read raises instead of falling back (align.py:357-362).

### tree

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `tree.model` | string | S | none | an IQ-TREE `-m` argument | Snakefile:312 |
| `tree.ufboot` | int | no | flag omitted | falsy omits `-B` | Snakefile:317-318 |
| `tree.alrt` | int | no | flag omitted | falsy omits `-alrt` | Snakefile:319-320 |
| `tree.fast` | bool | no | false | bool only | config.py:145-147; Snakefile:322 |
| `tree.seed` | int | no | 20260819 | int >= 0 | config.py:35, :151-153; Snakefile:323 |
| `tree.extra_args` | string | no | empty | any | Snakefile:324. Absent from the template. |
| `tree.binary` | string | no | first found of `iqtree3`, `iqtree2`, `iqtree` on PATH; if none is found the `ml_tree` rule stops when it runs, with a message naming the three names and `tree.binary` (a dry run still works) | any | Snakefile:107-119. Absent from the template. |
| `tree.method` | | | not read | Defect list A. `tree.threads` was removed 2026-12-30 under DR-016 (nothing read it; a config that still sets it is ignored without a message). The Snakefile hardcodes `threads: 8` (Snakefile:327). The `drt_run` rule uses `threads: 2` and BEAST seed `1{rep}` (Snakefile:540-543). |

### temporal_signal

The section is optional only by being absent. `cfg.get("temporal_signal", {})` (config.py:493) returns `None` for an explicit `temporal_signal: null`, and validate() then crashes with an AttributeError.

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `min_r_squared` | float | 0.10 | any | gates.py:187, fallback :192 |
| `min_span_years` | float | 5.0 | any | gates.py:188, fallback :192 |
| `permutations` | int | 1000 | any | gates.py:186, fallback :192 |
| `on_fail` | string | `stop` | stop, warn, or absent. An explicit `on_fail: null` passes validation (config.py:494) but is a gate bypass: Snakefile:169 uses `.get("on_fail", "stop")`, which returns `None` for an explicit null, and the filter at :170-171 then treats a failing locus as passing, with no warning. Only an absent key gives `stop`. | config.py:494; Snakefile:169 |
| `max_concentration`, `on_weak` | | | not read | Defect list A. `max_concentration` is unread, but temporal.py hardcodes 0.75 (temporal.py:236, :261): a concentration above 0.75 adds a note and downgrades the verdict from pass to weak, whatever the config says. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**

`on_fail: warn` sends a dataset with no demonstrated clock signal to BEAST. The filter is at Snakefile:170-171; config.py:496-501 is its warning. Snakefile:174-180 is the message printed when the gate blocks (the `stop` case).

### beast

| Key | Type | Required | Default when absent | Accepted | Read by |
|---|---|---|---|---|---|
| `beast.clock_rate_prior` | float or null | no | null: centred on the measured RTT slope | in [1e-9, 1e-1] subs/site/yr | config.py:349-373; beastxml.py:28-50 |
| `beast.clock_rate_source` | string | no | none | any. A set prior with no source warns. | config.py:362; beastxml.py:45 |
| `beast.clock_model` | string | no | `relaxed_lognormal` | `strict` or `relaxed_lognormal`. Any other string is a config error from `validate()` (so `wildphylo config validate` and every step that loads the config stop), and `clock_blocks` in beastxml.py also raises ValueError. | beast.py:1130 |
| `beast.tree_prior` | string | no | `coalescent_constant` | not validated. `coalescent_constant`, `coalescent_skyline`, `birth_death`; anything else raises ValueError (beastxml.py:120). | beast.py:1129; beastxml.py:63-122 |
| `beast.chain_length` | int | no | 100000000 | any | beast.py:1137 |
| `beast.n_chains` | int | no | 1 | any | validate() only (config.py:375-387). The number of chains run is the number of `beast.seeds` (Snakefile:473 and following). |
| `beast.seeds` | list of int | V | none | at least `n_chains`, no duplicates | config.py:380-387; stepargs.py:103-109; Snakefile:473, :503, :517 |
| `beast.burnin_fraction` | float | S | gates 0.10; `mcc_tree` has none (KeyError) | fraction | Snakefile:520; gates.py:711, :916, :1374 |
| `beast.min_ess` | int | no | 200 | any. Precedence is `order = (args.min_ess, config_min_ess) if args.build_dir else (config_min_ess, args.min_ess)` (gates.py:735): with `--build-dir` an explicit CLI flag wins over the config, without it the config wins. The help text at gates.py:667-668 agrees. | preflight.py:309; gates.py:735 |
| `beast.substitution_model` | string | no | HKY+G4, hardcoded | not read | Defect list A (beastxml.py:4-6 states the key "was ignored") | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).

The `mcc_tree` burn-in is `int(burnin_fraction * 100)` (Snakefile:520), which truncates: 0.29 gives 28, 0.07 gives 7. The gates use the float, so `mcc_tree` can summarise with a different burn-in than the one the gates tested. Use fractions that are exact in whole percent (0.10, 0.25).

`beast.discrete_trait`. Optional as a whole. Sub-keys are validated only when `enabled` is true (config.py:390, :434).

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `enabled` | bool | false | any | Snakefile:133; beast.py:1218 |
| `trait` | string | `host_group` in config.py:391 and layout.py:53, but `host` in beast.py:1031 and auspice.py:354 | a non-`host_group` value warns | See defect below |
| `symmetric` | bool | true | any | beast.py:1034; config.py:420 |
| `bssvs` | bool | true | any | beast.py:1035 |
| `poisson_lambda` | number | none | any | beast.py:1036. Absent from the template. |
| `signal_gate` | bool | true | any. `signal_gate: null` turns the gate off silently: config.py:450 warns only on `is False`, while Snakefile:134 treats any falsy value as off. | Snakefile:134; config.py:450 |
| `signal_permutations` | int | gate default | int >= 1; below 99 warns | config.py:437-449; gates.py:917 |
| `on_no_signal` | string | `stop` | stop, warn, or absent | config.py:435; gates.py:921 |

Defect: `beast.discrete_trait.trait` has two code defaults. A config that sets it is consistent. A config that omits it gets `host_group` in the layout and the validator and `host` in the BEAST XML builder and the Auspice step. The two stages can then disagree on the trait name. The template always sets it (template line 149), which hides the problem.

`beast.date_randomisation`. Required as a whole, not optional: Snakefile:556 hard-indexes `replicates` at parse time regardless of `enabled`, so removing the section is a KeyError.

| Key | Type | Default | Accepted | Read by |
|---|---|---|---|---|
| `enabled` | bool | false | any | Snakefile:192; config.py:467 |
| `replicates` | int | none | warns below 10 | Snakefile:556; gates.py:1272-1275 |
| `on_fail` | string | `stop` | stop, warn, or absent. An explicit null also gives `stop` here (gates.py:1378, `or "stop"`), unlike `temporal_signal.on_fail`. | config.py:468; gates.py:1378 |
| `chain_length` | int | not read | see below | |

`date_randomisation.chain_length` is validated but, as far as the code shows, unused. config.py:481-490 warns when it is under a tenth of `beast.chain_length`, and the help text at gates.py:1118 tells the user to raise it. beast.py builds each replicate XML from `args.chain` (the `drt` mapping, beast.py:1263-1267), and `args.chain` is `beast.chain_length` (beast.py:1136-1137). The Snakefile passes no chain length of its own. Conclusion from reading, not from a run: every replicate runs the full `beast.chain_length`. That changes the cost of the test by a factor of up to 5 for the template values (100,000,000 against 20,000,000 as the template implies) and contradicts the warning text. A test run of a replicate XML would settle it.

Two more facts about the test. Replicates always use `date_policy="midpoint"` (beast.py:1080). The ESS threshold for the test is the `--min-ess` flag of the DRT gate, default 100 (gates.py:1060, :1406), not `beast.min_ess`.

### subsample

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `subsample.target_tips` | int | S | none | Snakefile:403; beast.py:426-428 |
| `subsample.year_bin` | int | S | 5 on the CLI | Snakefile:405; beast.py:429-430 |
| `subsample.seed` | int | S | `DEFAULT_SEED` on the CLI | Snakefile:404; beast.py:431-432 |
| `subsample.strata` | list | no | not read | Defect list A. The grid is fixed at clade by host group by year bin (beast.py:244-250). GLOSSARY.md states the same grid. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).

Defect, now fixed: the GLOSSARY entry for stratum read "host group x country x year bin", disagreeing with beast.py:244 ("clade x host group x year bin"). GLOSSARY.md now carries the correction, notes that `subsample.strata` is unread, and has entries for the whole-genome locus and reservoir candidate.

### nextstrain

| Key | Type | Required | Default when absent | Read by |
|---|---|---|---|---|
| `nextstrain.build_name` | string | S | none | Snakefile:90, :184. It names the Auspice dataset (GLOSSARY: dataset name) and never contains a date. |
| `nextstrain.title` | string | no | `cfg["id"]` | auspice.py:460 |
| `nextstrain.maintainer` | string | no | none | auspice.py:478 |
| `nextstrain.colour_by` | list | no | none | auspice.py:410, with `color_by` accepted as an alias. The `color_by` alias is undocumented. |
| `nextstrain.geo_resolutions` | list | no | none | auspice.py:476 |
| `nextstrain.description` | string | no | generated from gate verdicts and provenance | auspice.py:434 |
| `nextstrain.acknowledgement` | string | no | the README's text under "Acknowledgement of originating and submitting laboratories" (`_DEFAULT_ACKNOWLEDGEMENT`) | auspice.py, end of the description (DR-021). It comes after the description and the gate verdicts, after a blank line. A blank value (empty, whitespace only, or null) counts as left out, so a build always carries an acknowledgement. A set value is used with its leading and trailing whitespace removed. A value that is not a string is a validation error (config.py). |
| `nextstrain.build_url` | string | no | none | auspice.py:474 |
| `nextstrain.update.min_new_accessions` | int | no | 1 | publish.py:116 |
| `nextstrain.update.max_new_accessions` | int | no | 10**9 | publish.py:117 |
| `nextstrain.update.alert_on_tmrca_shift_years` | float | no | 5.0 | gates.py:1839-1841, fallback :1850 |
| `nextstrain.update.alert_on_sequence_loss` | bool | no | true | gates.py:1842-1844, fallback :1850 |
| `nextstrain.update.schedule`, `nextstrain.update.keep_builds` | | | not read | Defect list A |

The defaults for the two `alert_on_*` keys are the fallbacks at gates.py:1850 (`max_tmrca_shift` 5.0 years, `alert_on_sequence_loss` true). The template matches.

## Cross-key constraints

1. `locus` against `loci`. Exactly one (config.py:99-105). `loci` is for a segmented pathogen (config.py:25-26), but nothing stops an unsegmented config from using `loci`, which only warns (config.py:169-174).

2. The `loci` block is validated by a separate path. Everything from the duplicate-name check through `hosts.vector_policy` and per-locus clock priors sits inside `if loci is not None` and ends with `return _finish(...)` (config.py:159-258). A single-`locus` config never reaches the `vector_policy` check (the `references.assign_from` check was removed 2026-12-30 under DR-016). Conversely, the `coordinate_reference` checks run only for single-`locus` configs (config.py:267-299); a `loci` config gets none of them.

3. `segments.*` applies only when `loci` is set and `virus.segmented` is true (config.py:176-207). With `segmented: false` the settings are ignored in a workflow run. curate.py:558 reads `segments.isolate_key` always, but it has effect only when more than one locus is analysed (curate.py:559). The Snakefile runs the congruence step only when `CONGRUENCE` holds: segmented, more than one locus, and `congruence_gate` on (Snakefile:124-125), so `collapse_support` and `reassortant_threshold` are not read with `segmented: false`.

4. `virus.segmented` true with a single `locus` is a warning (config.py:260-265). With one or two analysed `loci` it is a warning (config.py:178-189).

5. Removed 2026-12-16 (home#372): the `segments.concatenate: always` check in validate() is gone.

6. `whole_genome` per DR-013. Specified, not implemented. DR-013 says the validator's alias and CDS checks apply only to the named-feature form. The validator has no branch for it (see the locus section). `coordinate_reference` becomes the completeness reference, so `coordinate_reference.accession` would stop being optional in spirit; the validator still treats it as a warning.

7. `references.include_as_anchors`. When false, `references.table` is not opened. When true and the table is missing, curation logs a warning and continues with no anchors (curate.py:221-226) and validate() says nothing. DR-014 is the decision record for fetching anchors deliberately.

8. `beast.discrete_trait.*` when `enabled` is false. Every sub-key is unchecked: a wrong `on_no_signal` or `signal_permutations` passes (config.py:390, :434). The state-count warning also needs a parsable host table (config.py:390).

9. `beast.date_randomisation.*` when `enabled` is false. Sub-keys are unchecked (config.py:467), except that the section and `replicates` must still exist for the Snakefile to parse (Snakefile:556).

10. `beast.clock_rate_prior` against `beast.clock_rate_source`. A prior with no source is a warning (config.py:362-367). A null prior is also a warning (config.py:368-373): the prior is then centred on the measured RTT slope, which is the recommended default for a new pathogen. A per-locus prior wins over the global one (beastxml.py:37-46).

11. `beast.seeds` against `beast.n_chains`. Seeds must number at least `n_chains` (config.py:381). Chains run equal the number of seeds, not `n_chains`, so a config with `n_chains: 2` and three seeds runs three chains.

12. `dates.min_year` below `dates.max_year` (config.py:136). Both bound the plausible collection year for the whole build.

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
| `tree.threads` | 112 | Removed 2026-12-30 under DR-016. Snakefile:327 sets `threads: 8` |
| `temporal_signal.max_concentration` | 128 | concentration is computed and reported, never thresholded from config | Removed 2026-12-15 (DR-016).
| `temporal_signal.on_weak` | 130 | Snakefile:169-171 branches on the verdict and `on_fail` only | Removed 2026-12-15 (DR-016).
| `beast.substitution_model` | 140 | HKY+G4 hardcoded. Highest risk. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).
| `subsample.strata` | 174 | grid fixed in beast.py:244. Highest risk. | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.** Removed 2026-12-15 (DR-016).
| `segments.exclude_reassortants_from_dta` | 73 | in a commented block. Highest risk. |
| `nextstrain.update.schedule` | 183 | |
| `nextstrain.update.keep_builds` | 184 | |

That is seventeen keys. The audit summary said about 14; its own itemised list has seventeen, and this table follows the list. Two further keys are read only by validate() and change nothing: `hosts.vector_policy` (the `exclude` value of `imprecise_date_policy` is now an error, DR-022; see the dates section).

Keys read only by validate() and by nothing downstream:

| Key | Reader |
|---|---|
| `beast.n_chains` | config.py:375-387. The gates use the count of chain files (gates.py:758). |
| `locus.coordinate_reference.accession` | config.py:294-299 |
| `locus.coordinate_reference.cds` | config.py:274-293 |
| `hosts.reservoir_candidates` | Removed 2026-12-30 under DR-016; the check at config.py:331-335 is gone |
| `hosts.vector_policy` | config.py:243-251 |
| `references.assign_from` | Removed 2026-12-30 under DR-016; the check at config.py:237-241 is gone |
| `hosts.min_group_size`, `hosts.dta_other` (pipeline-wise) | preflight.py:162, :194 in `check_trait_states`, which nothing calls; `dta_other` also feeds validate()'s printed state count (config.py:403) |
| `segments.concatenate` (values `never`, `if_congruent`) | config.py:190 | **Removed 2026-12-15 (DR-016, #14): never implemented, deleted from the template and shipped configs.**

The coordinate-reference warning (config.py:294-299) says annotation positions "will fall back to alignment columns" when the accession is unset. No config read implements either branch. The auspice rule passes no `--reference` (Snakefile:567-585), so `pick_coordinate_reference` (auspice.py:538-551) picks the least-gapped sequence of the alignment. `coordinate_reference.accession` is never used to choose it, so setting it changes nothing, and annotation uses an arbitrary alignment member, not alignment columns. The warning is misleading in both directions. Fixed 2026-12-30 (wildphylo#15, home#582): `pick_coordinate_reference` takes the configured accession when it is in the alignment, and the warning now says the least-gapped sequence is used when the key is unset. The auspice rule still passes no `--reference`; `auspice entropy` reads the accession from `--config`.

`locus_opt` (Snakefile:137-148) is a helper that falls back from a locus key to `dates` then `beast`. It is defined and never called (grep of the Snakefile). Per-locus fallback is done in Python (beast.py:1132-1133, beastxml.py:37-46) instead.

## Defect list B: keys the code reads that the template never mentions

A config built from the template cannot express these, and the template cannot be used to write a segmented config.

| Key | Reader |
|---|---|
| `virus.segmented` | config.py:156; Snakefile:123 |
| `virus.reassortment_expected` | never read since 2026-12-16 (check removed) |
| `virus.expected_rate_range` | preflight.py:247 |
| `loci` (the whole list form) and `analyse`, `segment`, per-locus `aliases`, `clock_rate_prior`, `clock_rate_source`, `imprecise_date_policy` | config.py:159-258; curate.py:150; beastxml.py:37-40 |
| `hosts.dta_states` | config.py:340, :400; beast.py:1009; auspice.py:365; gates.py:964 (traitsignal.py:68 and :261 are a docstring and an error message, not reads) |
| `hosts.dta_other` | config.py:403 only (preflight.py:162 is uncalled) |
| `hosts.vector_policy` | config.py:243 |
| `references.assign_from` | Removed 2026-12-30 under DR-016; the check at config.py:237 is gone |
| `tree.binary`, `tree.extra_args` | Snakefile:107, :324 |
| `beast.discrete_trait.poisson_lambda` | beast.py:1036 |
| `nextstrain.build_url`, `nextstrain.description`, `nextstrain.color_by` | auspice.py:474, :434, :410 |
| `nextstrain.update.min_new_accessions`, `max_new_accessions` | publish.py:116-117; preflight.py:89 |
| `accept_unreviewed`, `build_date` (Snakemake-level) | Snakefile:267, :55 |

Only the shipped configs use some of them (`btv.yaml` lines 20, 168, 178, 199; `cdv-smoke.yaml` lines 4, 58, 64, cited from the audit and not re-read here). `nextstrain.colour_by` is read, so it is not unread. Its alias `color_by` is the undocumented one.

## What validation does and does not catch

Mechanics. `validate()` returns `(errors, warnings)`, both lists of strings (config.py:93-96). Errors raise `ConfigError` and block the run. Warnings are stored in `_warnings` and do not. `wildphylo config validate` (and `python -m wildphylo.config`) prints them. `--strict` counts every warning as a failure (config.py:555-556). The command skips any file whose name starts with `_` (config.py:542), so the template is never validated, and drift between it and the code is not caught in CI.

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

`--strict` cannot pass for two common configs. The state and rate count at config.py:424 is emitted for every config with the discrete trait enabled and a parsable host table, and the null clock prior warning at config.py:369 is emitted for the template's recommended default. A `--strict` run therefore fails every config that follows the template's own advice.

### Configs that validate and are still wrong

1. A clock prior copied from another virus. validate() checks only that the rate lies in [1e-9, 1e-1] and warns if no `clock_rate_source` is set, so it passes validation. It does not pass the build silently: beast.py:1173 calls `check_clock_prior` before writing the XML, and preflight.py:279-285 raises an error and refuses to write the XML when the prior is more than 10 times or less than 0.1 times the measured root-to-tip slope. Between 3x and 10x it warns (:286-291). The remaining gap is a wrong prior within 3x of the slope, and the `virus.expected_rate_range` check, which runs only when that key is set and the prior is non-null (preflight.py:258, :269).
2. A host table whose specific patterns are shadowed by general ones. `audit_host_table` reports this as a warning (config.py:318). A run is not stopped by it, and hosts matched by the general rule are assigned the wrong host group.
3. A capped fetch published as an analysis. `fetch.max_records` yields a warning only (config.py:119). It is flagged, not refused. publish.py:192-195 skips any config with a truthy `fetch.max_records` in the scheduled rebuild (not when an explicit `only` id is given). fetch.py:268-278 logs the cap and skips the comparison with the previous build. `provenance.json` records `config_warnings` (Snakefile:626), which include the max_records warning.
4. An empty `hosts.wild_groups` on a non-carnivore pathogen. Falls back to the CDV carnivore set with no message (beast.py:419-425).
5. A mistyped `exclude.vaccine_patterns_file`. No vaccine strain is excluded (curate.py:191-192).
6. An edited unread key. Changing `substitution_model`, `strata`, `lab_passaged`, `exclude_reassortants_from_dta` or `max_concentration` changes nothing and warns of nothing.
7. A `tree_prior` typo passes validation and raises ValueError at XML generation (beastxml.py:120), after fetch, curation, alignment, the tree and the temporal gate have run. A `clock_model` typo is now a validation error (home#376).
8. A `dta_states` mapping that collapses distinct hosts, or an unset one that leaves one state per group. The first is a modelling choice validation cannot judge; the second is warned (config.py:415).
9. A trait name omitted from a config with the trait enabled. Stages disagree on `host` and `host_group` (see the defect under `beast.discrete_trait`).
10. A DRT chain length believed to be short. It is not applied (see the defect under `beast.date_randomisation`).
11. `temporal_signal.on_fail: null`. Passes validation and lets a failing locus go on to BEAST with no warning (Snakefile:169-171). A gate bypass.
12. `hosts.vector_policy`. Validated, then ignored. (`references.assign_from` was removed 2026-12-30 under DR-016, and `imprecise_date_policy: exclude` is refused since DR-022.)
13. A `burnin_fraction` that is not a whole percent (0.29 gives 28 in `mcc_tree`, Snakefile:520).
14. Null sections. `hosts.wild_groups: null` and `temporal_signal: null` were crashes in validate(); both are now reported as errors. A 3-element `coordinate_reference.cds` is silently ignored (config.py:276). `dates.max_year: 0` is unset to validate() (config.py:128 uses `or`) but 0 to curate (curate.py:375, dates.py:108 tests `is None`).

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

Warnings it produces: no `coordinate_reference.accession` (config.py:294), and a null clock prior (config.py:369).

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
| `beast.burnin_fraction` | Needed by the `mcc_tree` rule; absent, the dry run passes, the gates use 0.10, and `mcc_tree` fails after the chains have run. Truncated to whole percent (Snakefile:520). |
| `beast.date_randomisation.replicates` | The section and this key are needed to parse the Snakefile even with the test disabled. Set `enabled: true` to run it. |
| `alignment.mafft_args` | The MAFFT arguments. |
| `subsample.*` | Target tips, year bin width and seed for the stratified subset sent to BEAST. |
| `nextstrain.build_name` | The Auspice dataset name, and so the URL. |

Template against code: besides the three differences recorded above (`fetch.min_length`, `imprecise_date_policy`, `max_gap_fraction`), template `threads: AUTO` is unread, and `max_ambiguity_fraction` 0.05 and `min_identity` 0.80 match the code.

What the minimal config leaves on by default: the discrete trait is off (`enabled` absent), the date-randomisation test is off, the temporal gate stops on failure, tree search is full (not `-fast`), the date policy is `midpoint`, the clock prior is centred on the measured slope, and `tree.ufboot` and `tree.alrt` are omitted, so no branch support is computed. For a real analysis add `tree.ufboot`, `tree.alrt`, `hosts.wild_groups`, `locus.expected_length` and a `coordinate_reference`, and decide `dates.imprecise_date_policy` explicitly.

## Open questions

1. Do replicate chains run at `beast.chain_length`? Needs a test of one replicate XML.

Answered from the code since the first draft: a capped fetch is flagged, not refused (see "Configs that validate", item 3); `min_usable_length` has three defaults on three distinct paths (locus section); the Auspice step picks the least-gapped alignment sequence and ignores the accession (Defect list A); the two `alert_on_*` defaults are 5.0 years and true (nextstrain section).
