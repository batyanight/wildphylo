# Changelog

Changes that alter how a build is run or what it outputs: config keys added,
renamed or removed, changed defaults and thresholds, new or removed outputs,
and changes to the command line. Newest first. Scientific decisions behind a
changed number are in `docs/DECISIONS.md`.

## Unreleased

### Config

* `virus.reassortment_expected` is removed from `btv.yaml` and the test
  fixture. No code has read it since the concatenate check was dropped
  (home#372). A config that still sets it is now ignored without a message
  (wildphylo#15, "Validator robustness"; home#586; DR-016).
* Two defaults now match the template. `fetch.min_length`, when left out, is
  300, not 200. `locus.min_usable_length`, when left out, is 300 on the
  annotation-extraction path too, where it was 0, so a feature under 300 nt
  is now tagged `_too_short` there as it already was on the other two paths.
  Every shipped config sets both keys, so no shipped build moves. A config in a
  pathogen repo that leaves either key out gets the new default and should be
  looked at again (wildphylo#15, "Checks that cannot fire" and "Numeric and
  template drift"; DR-023).
* New optional key `nextstrain.acknowledgement` (a string). Every Auspice
  dataset description now ends with an acknowledgement, after the gate
  verdicts. Left out or blank, it is the README's text under "Acknowledgement of
  originating and submitting laboratories"; set, it is the config's text. A
  value that is not a string fails validation (DR-021, home#576, wildphylo#8).
* `gates.temporal_signal.on_fail` no longer accepts `null`. A config that set
  it to null now fails validation instead of falling through to the default.
* `hosts.wild_groups` has no built-in default. A config that subsamples by host
  group must list its own groups (#16).

* `hosts.reservoir_candidates`, `references.assign_from` and `tree.threads` are
  removed from the template, the shipped configs and the test fixtures, and
  `validate()` no longer checks the first two. Nothing read any of them (the
  Snakefile's thread counts are fixed numbers). A config that still sets one is
  now ignored without a message. A group listed in `reservoir_candidates` that
  the host table never produced used to warn, and an `assign_from` that named
  no locus used to be an error; neither is reported now (wildphylo#15,
  "Checks that cannot fire" and "Numeric and template drift"; DR-016).

### Behaviour

* The temporal-signal check's concentration threshold (0.75 of tips in one
  10-year window makes a build `weak`) is one constant in `temporal.py`, used
  for both the note and the verdict. It is not configurable and no verdict or
  note changes (wildphylo#15, "Validator robustness"; home#586).
* `dates.imprecise_date_policy: exclude`, and the same value in
  `loci[].imprecise_date_policy`, is a validation error. Nothing excluded any
  tip, so a config that set it ran as `midpoint`. The message says nothing
  implements it yet and names the two values that work, `midpoint` and
  `interval`. The unknown-value message now lists those two (wildphylo#15,
  "Checks that cannot fire"; DR-022).
* `wildphylo auspice entropy` uses `locus.coordinate_reference.accession` (or
  the `loci` entry named by `--locus`) as the coordinate reference when a
  sequence with that accession, with or without its version, is in the
  alignment. It used to ignore the key and pick the least-gapped sequence. When
  the accession is configured but not in the alignment it logs a warning naming
  it and uses the least-gapped sequence. `--reference` still wins and
  `--auto-reference` ignores the key. An exact match, version included, wins; a
  match without the version counts only when one sequence has that accession,
  and with several the step logs the accession and the candidates and uses the
  least-gapped sequence. The config is read from `--config`, which the step
  already has. Like `auspice dataset`, `auspice entropy` now validates that
  config even without `--build-dir`, and stops with a non-zero exit when it is
  invalid; it used to ignore `--config` there. The warning for an unset
  accession now says what happens instead of mentioning alignment columns (wildphylo#15, "Checks that
  cannot fire"; home#582).
* A segment pair with no split left after `segments.collapse_support` is now
  not compared: it has no entry in `pairwise_rf`, a note names the pair and the
  threshold, and with two segments the verdict is `unknown` (concatenation off).
  A build of weakly supported segments that read `congruent` before may now read
  `unknown`; look again at any concatenation that rested on such a verdict.
  `mean_rf` and `max_rf` in `congruence.json` are null whenever no pair of trees
  was compared: fewer than four shared taxa, a single segment, or no split left
  in any pair. The JSON of a single-segment or fewer-than-four-taxa result
  changes from 0.0 to null; a script that compares `max_rf` to a number fails on
  those. Two trees with no resolved split are also not compared when collapsing
  is off (DR-024, home#581, home#585).
* `beast xml` refuses an `interval` config whose tips have no usable date
  uncertainty: no `--metadata`, no `date_uncertainty_years` column, or only
  empty or zero values on tips that are not day-precision. It exits 1 before
  writing any file and names the input and the fix (DR-020). A hand run of
  `beast xml` with `--aln` and no `--metadata` under the interval policy now
  exits 1. It used to write fixed tip dates with a NOTE and exit 0. A build with some such tips also stops: a tip that is missing from the metadata, or that is not day-precision and has a blank or zero uncertainty, is named (up to 10 per group) even when other tips have uncertainty (home#575). Day-precision tips with zero or blank uncertainty still pass.
* Branch support is read from IQ-TREE's combined support labels (`SH-aLRT/UFboot`) (written when both `tree.alrt` and `tree.ufboot` are set) as the UFboot value. Before, `segments.collapse_support` never fired on such a tree and `tree clades` left the support columns empty. Congruence verdicts and clade support flags can change for trees with combined labels. The "splits with support below X were ignored" note is now written only when a split was collapsed A tree whose support labels cannot be read (three values, clade names) now gets a congruence note saying so when `segments.collapse_support` is set; no verdict or RF value changes (home#526; DR-019).
* `wildphylo gates compare --build-dir` on a multi-locus config no longer needs
  `--locus`: it compares every locus in one run and writes one
  `build_comparison.json`. The report gains a `loci` object (verdict per locus)
  and a `locus` key on findings that belong to one locus; the build `verdict` is
  `regression` if any locus is (home#536, home#549). Single-locus reports are
  unchanged. A locus that had a dataset in the previous build and has none now
  is a `regression` (exit 1; `publish dataset` refuses; DR-018), decided by the
  file existing and not by its parsing; a locus new in the current build is a
  note. A previous-build dataset that no current locus owns (a locus removed
  from the config, also when one locus is left) is a `regression` too; sidecar
  files and `.bak.json` backups are not datasets (DR-018, home#565). Each locus
  takes its previous dataset by name only, and R squared and clock slope are
  compared per locus. `rule all` now requests the comparison for an unblocked
  multi-locus config too.
* `rule all` requests the build comparison (`build_comparison.md`), so a
  default run compares the rebuild with the previous build. It is not
  requested when a locus is blocked by `on_fail: stop` (the rule needs every
  locus's dataset; the gate warning says so). A comparison verdict of `regression` makes the run exit non-zero
  (home#535, wildphylo#12 fault 2; DR-017). Target selection moved to
  `wildphylo.targets.select_targets`.
* `wildphylo gates compare` on a first build writes `build_comparison.json`
  (verdict `ok`, `first_build: true`) as well as the markdown, so `publish
  dataset` no longer returns 1 for a build with nothing to compare against
  (part of #12).
* `wildphylo config validate` reports an explicit null top-level section
  (`temporal_signal: null`, `hosts: null`, and the other sections it reads) as
  an error naming the key. It raised a TypeError or AttributeError, or for
  `virus`, `segments` and `references` accepted the null silently
  (home#517, wildphylo#15, "Validator robustness").
* `hosts.wild_groups: null` is a validation error ("hosts.wild_groups is null;
  give it a list or remove the key"), as a null top-level section is. It was
  reported as the warning "hosts.wild_groups is empty". An empty list still
  warns (wildphylo#15, "Validator robustness").
* `wildphylo config validate` reports a missing, empty or non-string
  `locus.name` (single `locus`) or `loci[i].name` as an error. A missing
  `locus.name` was a KeyError when the Snakefile was parsed, and an unnamed
  `loci` entry passed validation (wildphylo#15, "Validator robustness").
* The `ml_tree` rule stops with a message naming `iqtree3`, `iqtree2`, `iqtree`
  and the config key `tree.binary` when `tree.binary` is not set and none of
  the three is on PATH. It used to run `iqtree2` and fail with "command not
  found". A dry run still works with no IQ-TREE installed
  (wildphylo#15, "Numeric and template drift").
* The `mcc_tree` rule passes `logcombiner -burnin` the exact percentage of
  `beast.burnin_fraction` (0.29 gives 29, not 28; it was `int(f * 100)`). A
  fraction that is not a whole percent, such as 0.125, is now a validation error.
  A missing key uses 0.10, as the gates do. Shipped configs set 0.10, so no
  shipped result changes (home#516, wildphylo#15, "Numeric and template drift").
* Curation applies the minimum-length exclusion and the overlength check to
  multi-locus configs, not only to single-locus ones. A record is excluded when
  none of its loci is within bounds; if one locus is in bounds, the record is
  kept and only the out-of-bounds sequence is dropped from that locus's FASTA
  (home#519).
* `auspice dataset` publishes a tip whose host group has no `hosts.dta_states`
  entry as `hosts.dta_other`, the state BEAST reconstructed, instead of the raw
  group (home#527).
* `wildphylo gates compare` takes the previous build's Auspice JSON by the name
  of the current dataset. It took the alphabetically first JSON in the previous
  build's `auspice/`, so on a multi-locus build it compared one locus's TMRCA
  with another's and reported the difference as a shift. With several datasets
  and no name match it now compares nothing and the report says so, and a
  multi-locus current build never takes a differently named single dataset. An
  unreadable `--previous` is an error (exit 1) instead of a silent reroute
  (home#525).
* A unary node in a posterior tree (an extra single-child node, or a unary stem
  above the root) is now passed through instead of becoming a node whose left
  and right child are the same. The trait-signal statistics no longer count
  its tips twice (home#528).
* `wildphylo gates trait-signal` honours `hosts.dta_other`. `beast xml` pools
  host groups missing from `hosts.dta_states` into that state, but the gate
  turned them into '?' and pruned their tips, so it tested fewer states and
  tips than BEAST ran and could fail (or clear) a design BEAST never saw. With
  `dta_other: null` the tips are still pruned (home#524).
* `wildphylo gates temporal --metadata` now finds each tip's date precision.
  It keyed the table on `strain` (empty in `metadata_clean.tsv`) and looked up
  the whole `ACCESSION|group|year` label, so every tip was "unknown", the
  year-only share was always 0% and the year-only note never fired. The three
  committed temporal reports (builds/cdv-1200, cdv-clades, cdv-smoke) carry
  that wrong 0% and are not regenerated here. `datepolicy.recommend` also
  counts precision `none` as imprecise (home#520).
* A host string that names a host and a specimen ("Bos taurus, blood", "lung of
  Ovis aries") now resolves through the host table. The specimen-type guard
  runs only when no table rule matches, so a rule such as `cell culture` can
  fire. Records that were dropped as `host_unresolved` for this reason are
  kept (home#523).
* The temporal comparison gate reads `r_squared` and `slope` from
  `regressions[0]` of the temporal report, which is where the report writes
  them. Before this the comparison read two top-level keys that no report has,
  so a moved slope or TMRCA passed silently (part of #12).
* Curation stops on an unmapped host group or an unnamed lineage instead of
  carrying the record through. A build that used to finish with silently
  mislabelled metadata now fails and names the record.
* Locus aliases and vaccine-strain patterns match on whole words and read the
  GenBank `/note` field, so a locus name inside a longer word no longer
  matches. Word matching is case-insensitive and Unicode-aware.
* The lineage check is skipped, not failed, when a config names no reference
  lineages.

### Added

* `wildphylo config doctor` reports a broken or partial install (#22).
* A docs prose check in CI (#23).

## v0.3.1 (2026-12-14)

### Packaging

* Project URLs in the package metadata, and the licence moved to the PEP 639
  form (#17). No change to how a build runs.

## v0.3.0 (2026-11-11)

### Outputs

* The Snakefile ships inside the installed package, and
  `wildphylo.workflow_path()` returns its path. A build no longer has to run
  from a source checkout.
* Build artefacts are git-ignored. `drt_run` logs land in the working
  directory, which is recorded rather than changed.

## v0.2.1 (2026-11-11)

### Config

* `dta_states` keys are validated against the host table. A state the host
  table does not define is now a config error.
* A `--config` that cannot be read is a usage error (exit 2). Before, a
  missing or unreadable file fell back to defaults.

### Builds

* `cdv-smoke.yaml` declares the gate override that its capped fetch makes
  inevitable, so the smoke build no longer needs a manual override.

## v0.2.0 (2026-11-11)

First version with the stage command line.

### Command line

* Every stage is a `wildphylo <stage> <step>` subcommand. Each step takes
  `--config` and `--build-dir` and derives its paths from the build layout, so
  per-step path flags are gone.
* `stepargs.fail` is the one usage-error convention: the message is logged and
  the step exits 2.
* Every step validates its config through `config.load`; `validate_config` is
  gone.

### Config

* `fetch.max_records` caps a fetch to the first N records, for smoke builds.
* `tree.fast` passes IQ-TREE's `-fast` from the `ml_tree` rule.
* `tree.seed` now gives one tree for two builds of one alignment. What the seed
  guarantees under multithreading is documented.

### Builds

* The CDV analysis configs moved to `tests/fixtures/configs/`. The package
  ships `_template.yaml`, `cdv-smoke.yaml` and `btv.yaml` only.
* `check-updates` never schedules a rebuild of a capped (smoke) config.
