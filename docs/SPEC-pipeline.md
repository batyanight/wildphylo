# Specification: wildphylo

**Status:** draft, written 2026-12-14 against wildphylo 0.3.0 (`pyproject.toml`, `wildphylo.__version__`).
**Basis:** the code on `main`, read directly. Where this document and `README.md`, `CONTRIBUTING.md` or `docs/PLAN-stages.md` disagree, this document follows the code and the disagreement is listed in section 7.

This is the statement of what wildphylo is and what it guarantees. `docs/SPEC-eeev.md` is the build spec for one pathogen. `docs/PLAN-stages.md` is the implementation plan for the stage CLI. Neither says what the tool as a whole promises. Terms are those of `GLOSSARY.md`. Where a concept has no glossary term, the text says so rather than inventing one.

The words MUST, MUST NOT and MAY are used in the RFC 2119 sense. A MUST in sections 3 to 6 states intended behaviour and says what enforces it. Where nothing enforces it, the text says so and names the known counterexamples. Behaviour the documentation promises but the code does not provide is listed in section 7.

## 1. What wildphylo is

wildphylo is a config-driven pipeline that takes a pathogen config and builds a dated phylogeny of public GenBank sequences, with gates between the steps that test whether the data can support the next, more expensive step. It is a Snakemake workflow (`src/wildphylo/workflow/Snakefile`) plus the library code its steps share. Most rules call a `wildphylo <stage> <step>` subcommand. Six do not: `align` runs MAFFT, `ml_tree` runs IQ-TREE, `mcc_tree` runs `logcombiner` and `treeannotator`, `beast_run` and `drt_run` run `beast`, and `provenance` is a Python `run:` block. Section 3.1 lists which is which.

The problem it addresses, in the README's framing: most phylodynamics failures are not crashes. They are runs that complete and return a plausible number from a wrong premise (a clock prior from a different virus, an inverted time axis, a host label matched on a substring, a trait model with more rates than observed transitions, a TMRCA reported to the year from a decade of sampling).

### 1.1 The guarantee

The one-sentence guarantee, as far as the code supports it:

> A build run through the shipped workflow does not schedule the BEAST analysis for a locus whose root-to-tip temporal signal fails (unless the pathogen config sets `temporal_signal.on_fail: warn`), does not produce an Auspice dataset from chains that fail the convergence gate, and, when a discrete trait analysis is enabled, does not produce one from a trait with no signal (unless `on_no_signal: warn`); every other gate reports a verdict and does not block.

That is narrower than the README, which describes every gate as a stopping point. Section 4.9 gives the per-gate table of what stops and what only advises. The guarantee holds for a run started as `snakemake ... all`. A target requested directly, such as a BEAST log or an Auspice JSON, bypasses the temporal gate (section 4.3).

The tool does not guarantee that a passing build is scientifically correct. A gate tests a necessary condition (for example, that dates explain divergence at all), not a sufficient one.

## 2. Scope

### 2.1 In scope

- Acquisition of nucleotide records from GenBank through Entrez (`fetch records`, using Biopython's `Bio.Entrez`). NCBI credentials come from `NCBI_EMAIL` and `NCBI_API_KEY`.
- Curation of records into a metadata table and a locus alignment input: host normalisation against a host table, date parsing with plausibility bounds, locus extraction, review of records that cannot be resolved (`curate metadata`, `curate review`).
- Alignment with MAFFT and a maximum-likelihood tree with IQ-TREE. Both are shell commands in Snakefile rules (`align`, `ml_tree`) and not registered steps. The registered `align qc` step inspects the alignment. The only registered step in the `tree` stage is `tree clades`, which the Snakefile never calls.
- Gates (section 4).
- Stratified subsampling, generation of BEAST 2 XML (including discrete trait blocks and date randomisation replicates), and summaries of BEAST output: MCC tree, jump history, state through time. The shipped workflow produces only the MCC tree (by `logcombiner` and `treeannotator`). The steps `beast jumps` and `beast state-through-time` exist but the Snakefile does not call them.
- Conversion of an MCC tree to an Auspice v2 dataset with a generated description, and comparison of a build against the previous build.

### 2.2 Out of scope

Each statement below was checked against the source and the Snakefile.

- Nextclade. No code in `src/`, the Snakefile or the shipped configs invokes it. `docs/PLAN-nextstrain-alignment.md` states that wildphylo has no Nextclade dataset and has no reference set to build one from. Lineage labelling is done by placing records against lineage references (the glossary terms lineage reference and anchor), which is a different mechanism.
- Genome assembly and raw reads. No step reads FASTQ, runs an assembler or a mapper, or accepts anything other than GenBank records as sequence input. A user with unassembled reads has to assemble and submit them elsewhere first.
- Running BEAST on a laptop in any reasonable time. The workflow calls an external `beast` executable (installed outside conda, per `CLAUDE.md`) and the code default for `beast.chain_length` is 100,000,000 states. `docs/PLAN-stages.md` records that the smoke build is run to the XML targets and not to rule `all`, because past the temporal gate `all` would start the full-length chains. The tool does not estimate run time. The step that belongs on a cluster is the BEAST chains, one per seed.
- General phylogenetics. There is no support for arbitrary tree inference workflows, other substitution models (the BEAST XML hard-codes HKY with four gamma rate categories, and `beast.substitution_model` is not read; see sections 5 and 7.2), or analyses without sampling dates. The temporal gate requires at least 3 dated tips and the whole design assumes a dated, measurably evolving population.
- Pathogen-specific content in code. See the invariant in section 5, which has known exceptions.

### 2.3 Not done yet

The README says the acquisition and Nextstrain ends are being ported from the CDV implementation. As of this reading:

- Both ends exist as code. `fetch records` and `curate metadata` are Snakefile rules (`fetch`, `curate`), and `auspice dataset`, `auspice entropy`, `publish dataset` and `publish check-updates` are registered steps.
- `publish dataset` is not called by the Snakefile. `docs/PLAN-stages.md` says it needs a config key for the pathogen repo path, to be decided in phase 2.
- The Snakefile rule named `publish` runs only the comparison gate. It does not publish (section 4.8).
- The README's open item, an end-to-end run on CDV and then BTV, is not done. `docs/PLAN-stages.md` records one smoke build against NCBI (2026-11-11) run to the XML targets only, and notes that a smoke fixture that rule `all` can finish has not been made. `builds/cdv-smoke/20261113/` also exists untracked; How far it ran has not been inspected.
- The DR-013 `whole_genome` locus form is accepted as a decision but no code in `src/`, `tests/` or `config/` reads a `whole_genome` key (section 7.3).

## 3. The stage and step interface

### 3.1 Structure

- There are nine stages, listed in `cli.py` `STAGES`: fetch, curate, align, tree, gates, beast, auspice, publish, config (glossary: stage, which also counts nine). There are 20 registered steps: `fetch records`; `curate metadata`, `curate review`; `align qc`; `tree clades`; `gates temporal`, `congruence`, `convergence`, `trait-signal`, `drt`, `compare`; `beast xml`, `jumps`, `subsample`, `state-through-time`; `auspice dataset`, `entropy`; `publish check-updates`, `dataset`; `config validate`. A step is a subcommand of a stage, registered by the `@step(stage, name, help)` decorator in `cli.py`, which requires an `add_arguments_<name>` hook in the same module and registers `run(args) -> int`.
- The console script is `wildphylo.cli:main`. `main` parses arguments and returns the value of the step's `run`. The decorator does not wrap, normalise or interpret the return value.
- The docstring of `run` is the step's `--help` text.
- A step run by the Snakefile is called as `--config C --build-dir B` and, for per-locus steps, `--locus L`. In that form the step derives its inputs and outputs from the build layout (`wildphylo.layout.BuildLayout`) and takes tuning values from the config. Run by hand with explicit file flags, a step uses its own defaults, and the precedence between a flag and a config value can differ from the `--build-dir` form (convergence `--min-ess` is one case, section 4.5).
- The Snakefile MUST take every path from the build layout. Enforced by `tests/test_workflow_integrity.py` (section 5).

### 3.1.1 Which rules go through the CLI

The Snakefile calls 13 distinct steps. By rule:

- Through the CLI: `fetch` (`fetch records`), `curate` (`curate metadata`), `review_gate` (`curate review`), `alignment_qc` (`align qc`), `temporal_gate` (`gates temporal`), `congruence` (`gates congruence`), `subsample` (`beast subsample`), `beast_xml` and `drt_xml` (`beast xml`, the second with `--rep`), `convergence` (`gates convergence`), `trait_signal` (`gates trait-signal`), `drt_summary` (`gates drt`), `auspice` (`auspice dataset`), `publish` (`gates compare`).
- Direct shell, no wildphylo step: `align` (`mafft`), `ml_tree` (IQ-TREE, autodetected when the rule runs; no binary found stops the rule with a message naming `iqtree3`, `iqtree2`, `iqtree` and `tree.binary`), `mcc_tree` (`logcombiner`, `treeannotator`), `beast_run` and `drt_run` (`beast`).
- Python in the rule: `provenance` (a `run:` block that records the config hash, tool versions, accession list and git commit).
- Registered steps the Snakefile never calls: `beast jumps`, `beast state-through-time`, `auspice entropy`, `tree clades`, `publish check-updates`, `publish dataset`, `config validate` (the last is called by CI).

A consequence for the gates: IQ-TREE, MAFFT and BEAST are not behind a step, so nothing in `tests/` checks their command lines the way `test_every_step_the_workflow_calls_is_registered` checks the steps.

### 3.2 Exit codes

The exit code is not uniformly the verdict. This is the contract as implemented, and it replaces the sentence "the exit code is the verdict" in `CONTRIBUTING.md`.

- Intended: a step exits 2 on a usage error (`stepargs.USAGE_EXIT_CODE`), and exits 0 when it finishes without finding a problem. Nothing enforces this. No test or lint checks exit codes across steps. Counterexamples: `gates convergence` returns 1 for an unreadable `--config`, `gates trait-signal` and `gates drt` return 1 for a missing input file, and `fetch records` returns 2 for a missing NCBI email, which is an environment error and not a usage error.
- A step that cannot produce its result (missing or unreadable input, too few samples) exits 1 or 2 depending on the step; section 4 gives each gate's cases. Some such failures are uncaught exceptions, which exit 1 with a traceback (trait signal, section 4.6).
- A gate's exit code on a fail verdict depends on the gate and on flags. The table in section 4.1 is authoritative. A caller should not infer a verdict from exit 0 for temporal, congruence, trait-signal, drt or review-with-acceptance, and should read the verdict from the step's JSON output or log. Nothing in the repo enforces this, and the Snakefile itself relies on exit codes for convergence, trait signal and review.

### 3.3 Outputs and checks

- Steps write their reports under the build directory at paths given by the build layout.
- There is no `checks.json` file. `GLOSSARY.md`, `docs/PLAN-stages.md` and `CLAUDE.md` describe one per step; a grep of `src/` for that name finds nothing.
- The `Checks` object in `preflight.py` (fields `step`, `errors`, `warnings`, `notes`; `ok` is true when there are no errors) is produced by `check_fetch`, `check_curation`, `check_clock_prior` and `check_convergence`. It is logged by fetch and curate, raised by the BEAST XML step, and persisted in only one place: the `checks` key of `convergence.json`. `check_trait_states` is called by `beast xml` and refuses a run with unmapped host groups while `hosts.dta_other` is null.
- Temporal, congruence, trait-signal, drt and compare do not use `Checks`. Each writes its own JSON with its own note field: `notes` (temporal, congruence), `reasons` (trait-signal, drt), `findings` (compare). Review writes no JSON.
- Consumers that need a one-line reason from a gate (the Auspice description builder, `auspice.gate_summary`) read `reasons[0]` or `checks.errors[0]`, so temporal and congruence contribute an empty note.

### 3.4 Failed jobs delete their outputs

Snakemake removes the declared outputs of a job that fails. The temporal gate is written around this: its comment says a failing gate would destroy its own report, so it exits 0 on a fail verdict (`gates.py`, `Snakefile` checkpoint `temporal_gate`). The convergence, trait-signal, drt and compare rules do not have that protection. When they exit non-zero, their declared JSON and markdown outputs are removed and only the tee'd log in `logs/` keeps the report. For `publish`, which declares only the markdown output, the JSON survives. Read from the code comments and the rule definitions, not reproduced in a run.

## 4. Gate contracts

The glossary defines a verdict as `pass`, `warn` or `fail`. No gate emits `warn`. Each gate has its own vocabulary, listed below. The glossary has no term for those other values (weak, mixed, decoupled, unknown, inconclusive, ok, review), and no term for a gate that reports without blocking. This document uses "advisory" for that and "blocking" for a gate whose result stops downstream work, and neither is in `GLOSSARY.md`.

The glossary's gate list (review, temporal, congruence, convergence, trait signal, comparison) omits the date randomisation test, which has a gate step (`gates drt`) and is the seventh gate. The README's prose also omits it.

### 4.1 Overview

| Gate | Step | Always runs | Verdicts | Exit 1 on fail | Blocks |
|---|---|---|---|---|---|
| review | `curate review` | yes (an input of `align`) | none (marker file only) | yes, unless `--accept-unreviewed` | yes: `align` takes the marker as input |
| temporal | `gates temporal` | yes, per locus (from `gate_targets`) | pass, weak, fail | no, unless `--exit-nonzero-on-fail` (also exit 1 with fewer than 3 dated tips) | yes, by scheduling in `final_targets`, not by exit code |
| congruence | `gates congruence` | only if segmented, more than 1 locus, and `segments.congruence_gate` (default true) | congruent, mixed, decoupled, unknown | no, unless `--require-concatenation` and verdict not congruent | no |
| convergence | `gates convergence` | only for loci not blocked by the temporal gate (from `final_targets`) | pass, fail | yes, unless `--allow-fail` | yes: input of `mcc_tree`, `auspice`, `trait_signal`, `drt_summary` |
| trait signal | `gates trait-signal` | only if `beast.discrete_trait.enabled` and `signal_gate` (default true), and only for loci not blocked by the temporal gate | pass, weak, fail | yes with `--build-dir` unless `on_no_signal: warn`; no by hand | yes, as an input of `auspice`, unless `on_no_signal: warn` |
| date randomisation | `gates drt` | only if `beast.date_randomisation.enabled`, and only for loci not blocked by the temporal gate | pass, weak, fail, inconclusive | yes with `--build-dir` unless `on_fail: warn`; no by hand | no |
| comparison | `gates compare` | requested by rule `all` when no locus is blocked (section 4.8) | ok, review, regression | yes, only on regression, unless `--exit-zero` | no |

The Snakefile never passes `--allow-fail`, `--exit-nonzero-on-fail` or `--require-concatenation`. `--allow-fail` exists only on `gates convergence`, which contradicts the sentence in `docs/PLAN-stages.md` that gates take it generally.

### 4.2 Review gate

- Reads `needs_review.tsv` and counts its rows.
- A record enters `needs_review.tsv` only for an unrecognised host with a non-empty raw host field (`host_unrecognised`), or a non-empty raw date field that did not parse (`date_unparseable`, which includes a year outside the plausible range; only an explicitly unknown date is excluded). A record with an empty host or an empty date field never reaches review. Length and frame flags go to `flagged.tsv` and never gate.
- Writes a marker file and nothing else. There is no verdict file.
- Exits 1 when there are rows and `--accept-unreviewed` is not set; the stale marker is removed first. With rows and `--accept-unreviewed` it logs a warning, writes the marker and exits 0. With no rows it writes the marker and exits 0.
- The Snakefile passes `--accept-unreviewed` only when the Snakemake config key `accept_unreviewed` is truthy. That key is top-level, read only by the Snakefile, and appears in no shipped config.
- Blocks: the rule `align` lists the marker as an input, so a refusal stops everything downstream.
- `curate metadata` has its own `--accept-unreviewed`. Its help text says "Do not fail when needs_review.tsv is non-empty", but it only suppresses a warning. `curate metadata` exits 1 only on `check_curation` errors (nothing retained). `check_curation` warns, without failing, when under 10 percent of records are retained, when one exclusion reason accounts for over 50 percent, or when `needs_review` is non-empty.

### 4.3 Temporal gate

- Reads the ML tree and metadata (`decimal_year`, `date_precision`). If the metadata lacks dates it falls back to dates in the tip labels (`ACCESSION|group|decimal_year`; the label contract is in section 6, item 8). The tree is midpoint-rooted unless `--no-midpoint-root` is given (the Snakefile does not give it). The verdict is driven by the first entry of `regressions` only.
- Writes `temporal/<locus>_temporal_signal.json`, `.md` and `_root_to_tip.png`. JSON keys seen in `builds/cdv-smoke/20261113/temporal/H_temporal_signal.json`: concentration, earliest, frac_year_only, latest, n_tips, notes, occupancy, permutation_n, permutation_p, precision_counts, regressions, span_years, verdict.
- Verdict (`temporal.py`):
  - fail if the root-to-tip slope is not positive, or the permutation p-value exceeds 0.05, or the sampling span is below `temporal_signal.min_span_years` (default 5.0 years). Also an immediate fail, reported as an inverted time axis, when the slope is negative with magnitude within 0.05 of 1 and R² above 0.80.
  - weak if not fail and R² is below `temporal_signal.min_r_squared` (default 0.10), or the concentration of samples in the densest 10-year window exceeds 0.75.
  - pass otherwise.
- Config keys with effect: `temporal_signal.min_r_squared`, `min_span_years`, `permutations` (default 1000), `on_fail` (`stop` or `warn`, absent means stop). Hard-coded: alpha 0.05, the concentration threshold 0.75 (one constant, `_CONCENTRATION_WEAK_ABOVE` in `temporal.py`, used for both the note and the `weak` verdict; not configurable, and the key `temporal_signal.max_concentration` was removed under DR-016), the 10-year window, the inversion tolerances, permutation seed 12345.
- Exit: 0 on pass, weak and fail; 1 on fail only with `--exit-nonzero-on-fail`; 1 with fewer than 3 dated tips; 2 on usage errors.
- What a fail stops: `final_targets` reads each locus's verdict from the checkpoint and schedules the Auspice, convergence, trait-signal and DRT targets only for loci that are not (fail and `on_fail` equal to stop). With several loci the decision is per locus. A weak verdict always proceeds. A blocked locus produces a log warning and the run exits 0.
- Limit of the enforcement: only `final_targets` consults the verdict. `subsample` and `beast_xml` list the temporal report as an input, which makes it a file-exists dependency and not a verdict check. A user who requests a downstream file directly (a BEAST log, the Auspice JSON) or forces `beast_xml` runs without the gate.

### 4.4 Congruence gate

- Applies only when `virus.segmented` is true, there is more than one locus, and `segments.congruence_gate` is not false. The gate's own `segments.*` keys are consulted only under those conditions. One key is read elsewhere: `curate metadata` reads `segments.isolate_key` (default `isolate`) whenever there is more than one locus, regardless of `virus.segmented` or `congruence_gate`. It decides whether tip labels carry the isolate or strain name or the accession, and that sets the shared-taxon set the congruence gate depends on.
- Reads the ML trees of every locus with `analyse: true`. Writes `segments/congruence.json`, `congruence.md` and `reassortant_candidates.tsv` (taxon, incongruence).
- `congruence.json` fields: segments, n_shared_taxa, pairwise_rf (keyed `a|b`), mean_rf, max_rf, reassortant_candidates, concatenate, verdict, notes.
- Verdict (`segments.py`): a pair of trees that keeps no split after collapsing is not compared (no `pairwise_rf` entry, a note names it; DR-024). The verdict comes from the pairs that were compared: unknown if none was, or if the compared pairs alone would give congruent while another pair was not compared (`concatenate` false); `mean_rf` and `max_rf` are null whenever no pair of trees was compared: fewer than four shared taxa, a single segment, or no split left in any pair. The not-compared case also covers two trees with no resolved split when collapsing is off. Unknown if fewer than 4 taxa are shared across the trees (`concatenate` false); congruent if the maximum pairwise normalised Robinson-Foulds distance is at most 0.15 (`concatenate` true); decoupled if at least 0.40; mixed in between. A reassortant candidate is a taxon whose mean pairwise Jaccard distance between 5-nearest-neighbour sets is at least 0.6.
- Branch support is read from a node's numeric label, or, for IQ-TREE's combined support label (`SH-aLRT/UFboot`), from its UFboot value (second number; DR-019). A label that is neither is not support. `tree clades` reads stem and internal-minimum support the same way. The note that weak splits were ignored is written only when at least one split was collapsed. When `collapse_support` is set and a tree has an internal label that cannot be read as support, the report adds a note naming the tree; verdicts and RF values are unchanged.
- Config keys with effect: `segments.collapse_support` (default 70.0; a negative value disables collapsing) and `segments.reassortant_threshold` (default 0.6). The RF thresholds and neighbour count are CLI-only (`--congruent-max-rf`, `--decoupled-min-rf`, `--neighbour-k`); setting `segments.congruent_max_rf` or `decoupled_min_rf` in a config has no effect.
- Exit: 0 whenever it runs; 1 only with `--require-concatenation` and `concatenate` false; 2 for unreadable trees, fewer than two trees, or mismatched names. The Snakefile rule does not pass `--require-concatenation`.
- What a fail stops: nothing. The rule `congruence` is requested by `gate_targets`, and no other rule takes its outputs, including `subsample` and `beast_xml`. It runs in parallel with the rest and not before `subsample` as the README diagram shows. A decoupled verdict reaches the Auspice description text and nowhere else.

### 4.5 Convergence gate

- Reads one BEAST log per seed (`beast.seeds`), discards a burn-in per chain (`beast.burnin_fraction`, default 0.10), and errors if fewer than 10 samples remain in a chain.
- Writes `beast/<locus>/convergence.json`, `combined.log` (pooled post-burn-in samples, `Sample` renumbered) and optionally a markdown report. JSON keys: verdict, n_chains, burnin, min_ess, logs, samples_kept, ess, ess_per_chain, overlap, hpd (`{parameter: [mean, lo, hi]}`) and checks (`step`, `errors`, `warnings`, `notes`).
- Verdict, from `preflight.check_convergence`: fail if any logged parameter's pooled ESS is below `beast.min_ess` (default 200), or any parameter's minimum pairwise overlap (OVL) between chains is below 0.5 (hard-coded). Otherwise pass.
- The pooled ESS is the sum of the per-chain ESS values. Two chains of ESS 100 pass at the default threshold. Every logged column except `Sample`, `state` and `STATE` is tested, including `posterior`, `likelihood` and `prior`. A constant column is given ESS equal to the sample count (`beastlog.py`), so it passes.
- Warnings do not change the verdict: a single chain, and an `interval` date policy with no tree-height or date-parameter ESS to test.
- Precedence of `min_ess`: with `--build-dir` the config value is used; with explicit file flags the flag is used. The precedence flips between the two forms.
- Exit: 1 on fail unless `--allow-fail`; 1 for a missing log, differing parameter columns between chains, or a config error.
- What a fail stops: the rule `convergence` is an input to `mcc_tree`, `auspice`, `trait_signal` and `drt_summary`, so exit 1 stops them. The rule's shell is `... | tee {log}` under Snakemake's default strict bash, so the non-zero exit propagates through the pipe; There is no shell override in the Snakefile. Per section 3.4, `convergence.json` and `combined.log` are deleted when the job fails.

### 4.6 Trait signal gate

- Applies when `beast.discrete_trait.enabled` and `signal_gate` (default true).
- Reads the posterior trees of every seed (burn-in `beast.burnin_fraction`, thinned, at most 1000 trees by default). Trait states come from `--traits` or from the tip label field, collapsed through `hosts.dta_states`; an unmapped host is pooled into `hosts.dta_other` when that is set, and becomes `?` and the tip is pruned only when `hosts.dta_other` is null.
- Writes `beast/<locus>/trait_signal.json` and `.md`. JSON fields: n_trees, n_tips, n_pruned, states, state_counts, n_permutations, ai and ps (each with name, observed, null_mean, null_lo, null_hi, p, direction), mc (per state), verdict, reasons, polytomies.
- Statistics: association index (AI), parsimony score (PS) and monophyletic clade size (MC), against a tip-label randomisation null.
- Verdict (`traitsignal.py`): pass if AI p and PS p are both below alpha (0.05); weak if one is; fail if neither. A pass is downgraded to weak if no state has an MC p below 0.05. The MC threshold is fixed at 0.05 and ignores `--alpha`. Fewer than two states raises `ValueError` (`traitsignal.py`). So do a trait mapping that matches no tip label, and tip labels with no field at the requested index (`gates.py`). The step does not catch these, so it exits 1 with a traceback regardless of `on_no_signal`.
- Config keys with effect: `beast.discrete_trait.signal_permutations` (fallback 1000), `signal_gate` (default true), `on_no_signal` (`stop` or `warn`, default stop), `beast.burnin_fraction`. Notes of low power are added at fewer than 5 tips per state and fewer than 20 tips.
- Exit: 1 on fail only when `exit_nonzero_on_fail` is on. With `--build-dir` it is on unless `on_no_signal` is `warn`. Run by hand it is off by default. The same data therefore exits 0 or 1 depending on how the step is invoked. The uncaught `ValueError` cases above are an exception to the `on_no_signal: warn` rule: a trait collapsed to one state by `hosts.dta_states`, or tips all labelled `?`, stops the run even when the user chose `warn`. The step also reads states from tip-label field 1 and ignores `beast.discrete_trait.trait`.
- What a fail stops: `auspice` lists the trait-signal output as an input when the gate is enabled, so exit 1 stops Auspice. `mcc_tree` does not depend on it. With `on_no_signal: warn` the step exits 0 and Auspice builds. A weak verdict exits 0 and proceeds.

### 4.7 Date randomisation test gate

- Applies when `beast.date_randomisation.enabled`. This is the gate the README leaves out.
- Reads the real chains' `combined.log` and the replicate logs `drt/<locus>/rep1` to `repN` (N is `beast.date_randomisation.replicates`; the template says 20). Parameter: the clock rate (`--clock-param`).
- Writes `drt/<locus>/drt_summary.json`, `drt.png` and markdown. JSON fields: verdict, reasons, n_replicates, n_overlapping, overlapping, real_outside_replicate_range, replicate_envelope, replicate_mean_spread, replicate_mc_error, low_ess_replicates, min_ess, real, replicates.
- Verdict: pass if the real clock-rate HPD overlaps no replicate HPD; weak if some overlap but the real mean lies outside the replicate envelope; fail otherwise. A fail or weak becomes inconclusive if any replicate has ESS below 100. A pass becomes inconclusive if the spread between replicates is below the within-replicate Monte Carlo error.
- Exit: 1 on fail only when `exit_nonzero_on_fail` is on; with `--build-dir` that is the default unless `beast.date_randomisation.on_fail` is `warn`. 1 on unreadable input.
- The message for an inconclusive verdict tells the user to lengthen the replicates with `beast.date_randomisation.chain_length`. Nothing reads that key (section 7.2), so the remedy it prescribes has no effect; replicate length comes from `beast.chain_length`.
- What a fail stops: nothing by dependency. `drt_summary` is requested by `final_targets`, and no rule takes `drt_summary.json` as an input (Auspice does not list it). The replicates are separate BEAST runs. Whether Auspice has finished before the DRT summary exists depends on run timing, which has not been measured. The Auspice description includes the DRT verdict only if `drt_summary.json` exists when the description is built. A failing DRT makes the `snakemake` invocation exit non-zero without removing a dataset already built.

### 4.8 Comparison gate

- Reads the two newest dated directories under the pathogen's `builds/<id>/`. This is not necessarily `--build-dir` and its predecessor. A rerun across midnight writes a new dated directory (the Snakefile warns when an unpinned build date differs from an existing one; pinning `build_date` resumes), so the newest directory can be half built.
- With fewer than two builds it writes a stub markdown report and exits 0. The stub path writes no `build_comparison.json`.
- Compares accession snapshots (`raw/*.acc`; a lost accession is an error when `--alert-on-sequence-loss` is on, which is the default, otherwise a warning; the same count with different members is a warning), temporal signal, gate verdicts, and TMRCA read from the Auspice `node_attrs.num_date` (a shift over `nextstrain.update.alert_on_tmrca_shift_years`, default 5.0, is an error).
- The temporal comparison is intended to warn when R-squared or the slope changes by more than 50 percent (hard-coded). It reads `r_squared` and `slope` from `regressions[0]` of the temporal JSON (section 4.3 lists the keys), the shape `gates temporal` writes, and it fires on a real build. In a multi-locus build it compares each locus's own report (`temporal/<locus>_temporal_signal.json`) and tags the finding with the locus.
- Gate verdicts: a drop in rank is an error. The temporal key carries the locus (`temporal:seg2`), so each locus is compared with its own past. Convergence and DRT are keyed per locus. Trait signal is read from `clades/*/trait_signal.json`, which the current layout does not write (`beast/<locus>/trait_signal.json`), so trait-signal verdicts are not compared. A gate report present in the old build and absent in the new one is a note, not a regression. Congruence and review are not compared.
- Verdict: regression if any error, review if any warning, else ok. With two or more builds it writes `build_comparison.md` and `build_comparison.json` (pathogen, previous, current, findings with level, area and message, verdict).
- Exit 1 only on regression, unless `--exit-zero`.
- Wiring: the Snakefile rule `publish` runs only this gate, takes the Auspice dataset of every locus as input and declares only the markdown output. `rule all` requests it through `final_targets` (`wildphylo.targets.select_targets`) when the temporal-signal gate blocks no locus (it passed, or `temporal_signal.on_fail` is `warn`; home#535, DR-017). With a locus blocked it is not requested, because its input would pull in that locus's dataset; the warning that names the blocked loci says so. A multi-locus config is requested like a single-locus one (home#536). `snakemake publish` still runs it by name. Before home#535 a plain `all` did not run it.
- Multi-locus config: the rule's input is expanded over the loci, so `publish` resolves for `btv.yaml` (the `{locus}` wildcard error of 2026-12-14 is fixed, and `tests/test_workflow_dag.py` requests `publish` and `all` for both shipped configs). `gates compare --build-dir` with no `--locus` compares every locus in one run (home#536): the TMRCA is read per locus from that locus's dataset (a locus with no dataset in either build, or one that is new in the current build, gets a note; a locus that had a dataset in the previous build and has none now is a regression, exit 1, DR-018, home#559; whether a build has a dataset is decided by the file existing, so an unreadable previous file does not hide a lost locus, and an unreadable current file is a regression that says so; an unreadable previous file beside a readable current one is a note; a dataset of the previous build that no current locus owns, a locus removed from the config, is a regression too (home#565; it applies whenever `--build-dir` and `--config` are given, whatever the number of loci and with or without `--locus`, `--current` and `--previous`, because the previous build's `auspice/` folder is then known; without `--build-dir` the config is not read, so neither the build name nor the loci are known and it is not applied. With one dataset compared, the removed locus is named in the finding's message only and the report has no `locus` or `loci` key). A file in the previous build's `auspice/` counts as a locus's dataset only when it is named `<build_name>_<locus>.json`, `<locus>` is no current locus, the name does not end in `.bak.json` (the backups `auspice entropy` writes) and `<locus>` is not an Auspice sidecar (`root-sequence`, `tip-frequencies` or `measurements`, bare or after a locus name and an underscore)). R squared and clock slope are compared per locus from each locus's own temporal report, and `build_comparison.json` gains a `loci` object (locus to verdict) and a `locus` key on each finding that belongs to one locus (a TMRCA finding, or a gate verdict keyed `name:locus`). Findings about the build as a whole (accessions) carry no `locus`. The build's `verdict` is the worst finding over all loci: one regressed locus makes the build a regression (home#549), and the per-locus verdicts stay in `loci`. A single-locus report has neither key. With `--locus`, `--current` or `--previous` the old one-dataset behaviour is unchanged. `publish dataset` reads only `verdict`.
- `publish dataset` is a separate step that refuses on a regression unless `--force`, and the Snakefile does not call it. It requires `build_comparison.json` (it returns 1 if the file is missing). After a first build the comparison step writes only the markdown stub, so `publish dataset` returns 1 and a first build cannot be published through this path without a hand-made comparison file. `.gitignore` re-includes `build_comparison.md` but not `build_comparison.json`.

### 4.9 What blocks and what advises

- Blocks by dependency and exit code: review (via `align`), convergence, and trait signal under the default `on_no_signal: stop`.
- Blocks by scheduling only: temporal, under the default `on_fail: stop`.
- Advisory, in the DAG: congruence, DRT, comparison (requested by `all` when no locus is blocked, DR-017), and every weak, inconclusive, mixed, unknown and review verdict.
- Bypassable by direct target request: the temporal gate. A failed gate that stops nothing while the run exits 0 is possible for temporal, and only a log line says why.

The sentence in `GLOSSARY.md` and `CLAUDE.md`, "a failing gate stops the run", is true for review, convergence and trait signal, true by scheduling for temporal, and false for congruence, DRT and comparison as the Snakefile runs them.

## 5. Invariants

These are the rules in `CLAUDE.md` restated as properties of the tool, followed by properties the code and tests establish. Each states what enforces it. "Nothing" means no mechanism was found.

1. The code holds nothing pathogen-specific. Enforced by: nothing. There is no test or lint that scans for taxa, rates or host names. Known exception: `DEFAULT_WILD_GROUPS` in `stages/beast.py` is a set of CDV carnivore host groups, used when `hosts.wild_groups` is absent or an empty list (the code tests truthiness, `if configured:`). The shipped template contains `wild_groups: []`, so a config derived from the template silently gets the CDV carnivore groups as its wild set, and the gate does not warn. The code comment says the default means nothing for a pathogen of ruminants or rodents. The hard-coded HKY with gamma substitution model is a modelling default and not a pathogen name, but it ignores `beast.substitution_model`.
2. NCBI email and API key come from the environment. Enforced by: `fetch.py` and `publish.py` read `NCBI_EMAIL` and `NCBI_API_KEY` from the environment or flags; `tests/test_fetch_and_curate.py::test_fetch_requires_email` covers the missing-email case. A config key carrying credentials is not rejected by the validator (a grep of `config.py` for email and key finds nothing). A user can put one in a YAML file and nothing objects.
3. A gate that fails stops the run. Enforced by: Snakefile dependencies and exit codes for review, convergence and trait signal; `final_targets` for temporal. Not true of the other gates (section 4.9). No test was found that a failing temporal verdict withholds downstream targets.
4. Every rebuild is compared to the previous one. Enforced by: `rule all` requests the comparison when the temporal-signal gate does not block it (`wildphylo.targets.select_targets`, `tests/test_targets.py`, DR-017, home#536); a multi-locus config is compared in one run by `gates compare` without `--locus`. Sections 4.8 and 7 describe other faults of the comparison itself that this list entry predates; check them before relying on it. Before home#535 the comparison was a manual step: a dry run of `all` for `cdv-smoke` on 2026-12-14 listed nine jobs and no `publish`. "A regression until explained" has no mechanism either: there is no record of an explanation. The only overrides are `--exit-zero` on the gate and `--force` on `publish dataset`.
5. A config is validated before any rule runs. Enforced by: the Snakefile calls `wildphylo.config.validate` at load and raises `WorkflowError` on errors, and logs warnings. CI runs `wildphylo config validate` on every shipped and fixture config (`configs` job). The template is never validated by this path because the CLI skips files whose names start with `_`; `tests/test_shipped_configs.py::test_template_refuses_to_run_unedited` checks only that it fails.
6. Every shipped config produces a resolvable DAG. Enforced by: the CI `dag` job runs a Snakemake dry run for every file in `config/pathogen/` not starting with `_`.
7. Every file path in a build comes from the build layout. Enforced by: `tests/test_workflow_integrity.py::test_snakefile_takes_every_path_from_the_build_layout`.
8. Every step the Snakefile or CI calls is registered, and every planned stage registers at least one step. Enforced by: `test_every_step_the_workflow_calls_is_registered`, `test_every_step_ci_calls_is_registered`, `test_every_stage_in_the_plan_registers_at_least_one_step`.
9. The workflow travels with the installed package. Enforced by: `test_the_workflow_ships_inside_the_package` and `wildphylo.workflow_path()`, which raises `FileNotFoundError` if the Snakefile is missing from the install.
10. The tree builder does not hard-code an IQ-TREE binary. Enforced by: `test_snakefile_does_not_hardcode_an_iqtree_binary` (the Snakefile autodetects iqtree3, iqtree2, iqtree).
11. Code quality gates: CI defines `lint` (`ruff check`, `ruff format --check`, `mypy`, strict on `src/`) and `test` jobs, the latter on Python 3.11 and 3.13. Nothing in the repo makes them required for merge. That depends on GitHub branch protection, which has not been checked.
12. Only the audit trail of a build is tracked in git. Enforced by: `.gitignore` excludes `raw`, `interim`, `aligned`, `tree`, `subsampled`, `beast`, `drt` and `logs` under `builds/*/*/` and re-includes `provenance.json` among others. No mechanism was found that makes raw data read-only, and `raw/*` is regenerated by `fetch` and not protected.
13. A validation check that never fires gives no assurance. A convention in `CONTRIBUTING.md` (every new check needs a test that makes it fire). Enforced by: review only.
14. Anything that changes a number (a threshold, a default policy, a prior) needs a decision record in `docs/DECISIONS.md`. Enforced by: review only. Several hard-coded numbers in section 4 (0.5 OVL, 0.75 concentration, 0.05 MC threshold, 50 percent comparison tolerance) have no entry. DECISIONS.md was not searched exhaustively.

## 6. Interfaces to the outside

What breaks if it changes. A pathogen repo (`docs/DECISIONS.md` DR-011, `docs/NEXTSTRAIN.md`) depends on these.

1. The release tag. A pathogen repo depends on wildphylo by release tag. `NEXTSTRAIN.md` suggests recording the version in the pathogen config as `pipeline.version`; no code in `src/` reads that key, so the pin is a convention and nothing checks that the installed version matches it. The installed version is `wildphylo.__version__` (0.3.0).
2. `wildphylo.workflow_path()`. Returns the absolute path of the Snakefile inside the package. A pathogen repo's wrapper Snakefile `include:`s it. Moving the Snakefile or changing this function breaks every wrapper.
3. The config schema (section 6.1). A pathogen's config lives in its own repo. Renaming or removing a key breaks it, and `wildphylo config validate` against the pathogen repo's config is the only guard. DR-011 notes that wildphylo's CI does not validate the pathogen repos' configs; the fixtures in `tests/fixtures/configs/` are frozen copies.
4. The build layout (`BuildLayout`): `builds/<id>/<YYYYMMDD>/<stage>/...`. Pathogen repos track the audit trail from it, and the comparison gate globs it.
5. The Auspice dataset: the JSON under `auspice/`, its filename (the dataset name, which determines the URL and never contains a date), the generated description, and the colourings. `docs/NEXTSTRAIN.md` owns the naming rules. The comparison gate reads `node_attrs.num_date` from this file.
6. The CLI: step names, flags and exit codes (section 3.2). The Snakefile and CI call steps by name, and tests check that they resolve.
7. The command line tools expected on PATH: `mafft`, IQ-TREE (`iqtree3`, `iqtree2` or `iqtree`), and `beast` (BEAST 2). The provenance record stores their versions, or "unavailable".
8. The tip-label contract `ACCESSION|host_group|decimal_year`, written by `curate metadata` and parsed by every downstream step (trait signal reads states from label field 1). For a multi-locus config the first field is the isolate or strain name (`segments.isolate_key`, default `isolate`, falling back to `strain`) and not the accession, so that segments of one isolate share a label.

### 6.1 The pathogen config contract

`validate()` returns `(errors, warnings)`, and `load()` raises `ConfigError` listing all errors. Errors block a run. `wildphylo config validate --strict` fails on any warning.

- Sections `validate()` requires: `id`, `name`, `fetch`, `dates`, `hosts`, `tree`, `beast`, and exactly one of `locus` or `loci`. If one is missing, `validate()` returns early and no deeper check runs.
- Sections the Snakefile reads without `validate()` requiring them: `nextstrain.build_name`, `alignment.mafft_args`, `tree.model`, `subsample.target_tips`, `subsample.seed`, `subsample.year_bin`, `beast.burnin_fraction`, `beast.seeds` (`validate()` treats missing seeds as an empty list and errors only if `n_chains`, default 1, exceeds it, so a config with neither fails validation with "beast.seeds has 0 entries but n_chains is 1", pinned by a test), and (when DRT is enabled) `beast.date_randomisation.replicates`, which `validate()` only warns about below 10 and never requires. A config without `nextstrain`, `alignment` or `subsample` passes validation and then fails with a `KeyError` when the DAG is built. The effective required set is therefore larger than the validated one.
- Enums `validate()` enforces: `dates.imprecise_date_policy` in midpoint, interval (default midpoint; the same set per locus; `exclude` is refused until something implements it, DR-022); `hosts.vector_policy` in exclude, state, annotate; `temporal_signal.on_fail`, `beast.discrete_trait.on_no_signal` and `beast.date_randomisation.on_fail` in stop, warn (the latter two only when the feature is enabled); `tree.fast` boolean; `tree.seed` non-negative integer; `fetch.max_records` integer of at least 1; `beast.discrete_trait.signal_permutations` integer of at least 1; `beast.clock_rate_prior` a float in 1e-9 to 1e-1.
- Cross-key rules: `beast.seeds` must be at least `n_chains` long with no duplicates; (the check that made `segments.concatenate: always` with `virus.reassortment_expected` an error was removed 2026-12-16, home#372); the whole `loci` block (duplicate names, analysed-locus count, per-locus clock priors, `hosts.vector_policy`, aliases) is checked only when `loci` is set, so a single-locus config never gets the `vector_policy` check. (`references.assign_from` was removed 2026-12-30 under DR-016.)
- Sub-keys of `beast.discrete_trait` and `beast.date_randomisation` are validated only when `enabled` is true.
- Not validated: `beast.tree_prior` is accepted as any string. An unknown `tree_prior` raises `ValueError` at XML generation, after the upstream steps have run. Tree priors are coalescent_constant, coalescent_skyline and birth_death. `beast.clock_model` is validated: only `strict` and `relaxed_lognormal` pass, anything else is a config error, and `clock_blocks` also raises `ValueError`. Defaults are coalescent_constant and relaxed_lognormal.
- Keys the code reads that `_template.yaml` does not mention: the `virus` section (`segmented`, `expected_rate_range`; `reassortment_expected` was removed 2026-12-30, DR-016), `hosts.dta_states`, `dta_other`, `vector_policy`, `tree.binary`, `tree.extra_args`, `beast.discrete_trait.poisson_lambda`, the `loci` form and its per-locus keys, `nextstrain.build_url`, `description`, `min_new_accessions`, `max_new_accessions`, and the Snakemake-level `build_date` and `accept_unreviewed`. The template cannot be used to write a segmented config. A template-derived config also triggers the unset-`dta_states` warning.
- Two code defaults disagree: `beast.discrete_trait.trait` defaults to `host_group` in `config.py` and `layout.py` and to `host` in `stages/beast.py` and `stages/auspice.py`. `dates.max_year` has no disagreement: absent or null means the current year plus one in both the validator (`config.py`) and `curate` (through `parse_collection_date`).
- `--strict` fails on a config with an enabled discrete trait whenever the host table loads and declares host groups, because a state-count-versus-rate warning is then emitted (it is not emitted without a loadable host table). It also fails on a config with a null clock prior (the template's recommended default), which warns.
- Scientific red flags that are warnings and not errors: a null clock prior, `dta_states` unset, `n_chains` below 2, `signal_gate` off, `on_no_signal: warn`, `temporal_signal.on_fail: warn`, permutations below 99.

## 7. Known gaps between the documentation and the code

These are statements that `README.md`, `CONTRIBUTING.md`, `GLOSSARY.md`, `CLAUDE.md`, `docs/PLAN-stages.md` or the shipped configs make and the code does not meet. None is a guarantee of the tool.

### 7.1 Gates

- `CONTRIBUTING.md` ("The exit code is the verdict"), `cli.py`'s module comment, `GLOSSARY.md` and `docs/PLAN-stages.md` ("exits non-zero on a fail verdict unless `--allow-fail`"): false for temporal, congruence, trait-signal and DRT by default, and for compare except on regression. Only `gates.py`'s own docstring is accurate for temporal, trait-signal and DRT.
- `GLOSSARY.md` ("verdict: pass, warn or fail"): no gate emits `warn`.
- `GLOSSARY.md`, `CLAUDE.md`, `docs/PLAN-stages.md` (per-step `checks.json`): the file does not exist and the schema is not shared across steps.
- `README.md` (congruence gate "refuses concatenation" and lets reassortants "be excluded from the trait analysis"; `GLOSSARY.md` repeats the second): nothing in `src/` reads `segments.concatenate` beyond validating it, `segments.exclude_reassortants_from_dta` has no reader, and `congruence.json` and `reassortant_candidates.tsv` are read downstream only for the Auspice description. `config/pathogen/btv.yaml` called the gate a "HARD GATE" until that comment was removed on 2026-12-30. DR-007 describes behaviour that has no implementation.
- `README.md` diagram: places congruence before `subsample` and draws every gate as a stop. The DAG runs congruence in parallel and nothing depends on it.
- `README.md` lists six gates and omits DRT; omits the 200 ESS and 0.5 OVL thresholds, that pooled ESS is a sum, and that trait-signal pass needs both AI and PS.
- `README.md` (comparison gate before publish): rule `publish` does not publish, and the README does not say a manual `publish dataset` follows.
- The temporal-gate and convergence-gate failure asymmetry (section 3.4) is not documented anywhere outside code comments.
- `config/pathogen/btv.yaml` set `temporal_signal.max_concentration` and `on_weak`. No code read either; both were removed 2026-12-15 (DR-016).
- `CLAUDE.md` calls `checks.json` part of the tracked audit trail and `.gitignore` re-includes it, although no step writes it. `.gitignore` re-includes `build_comparison.md` and not `build_comparison.json`, which `publish dataset` consumes.

### 7.2 Dead and inert config keys

Editing these has no effect and produces no warning. Twelve template keys are in this state (keys removed under DR-016 are no longer listed):

- `scientific_name`, `locus.product`, `locus.coordinate_reference.strain` and `lineage`, `exclude.lab_passaged`, `references.expected_lineages`, `alignment.aligner`, `alignment.trim`, `tree.method`, `segments.exclude_reassortants_from_dta`, `nextstrain.update.schedule`, `keep_builds`.
- Read only by `validate()`: `beast.n_chains` (the gates count log files), `locus.coordinate_reference.cds`, `segments.concatenate` (only the value `always` has an effect, and only as a validation error or warning).
- `beast.date_randomisation.chain_length` is compared against `beast.chain_length` by the validator, which warns on a short replicate, and the DRT gate's message names it as the remedy. No code applies it. Replicate XML is built from `beast.chain_length` (`stages/beast.py`, `args.chain`), so replicates run at the full chain length. Confirmed by reading the code, not by running a replicate.
- `exclude.lab_passaged` has a glossary term (lab passaged: "excluded when `exclude.lab_passaged` is true"), and nothing reads the key.
- The strata are built in code as clade, host group and year bin (`beast.py`), while the glossary says host group by country by year bin. The Snakefile never runs `tree clades` and never passes `--clades` to `beast subsample`, so every record has clade `unassigned` and the effective strata in the shipped workflow are host group by year bin.
- `subsample.seed` is read, but the selection is a deterministic ranking and the step's docstring says the seed does not change it.

The silent-wrong-science risk is highest for `substitution_model`, `exclude.lab_passaged`, `exclude_reassortants_from_dta`, `max_concentration` and `strata`: a user editing one believes the analysis changed.

### 7.3 Whole-genome loci

DR-013 is accepted and specifies a `locus.whole_genome` form. No file under `src/`, `tests/` or `config/` contains `whole_genome`. A config using it would be validated as an ordinary named-feature locus.

### 7.4 Other

- `validate()`'s early return on a missing section means a config missing several sections reports only the first batch of errors.
- `build_comparison` and `gate_verdicts` use a stale trait-signal path (section 4.8).

## 8. Limitations and open checks

- The comparison gate is requested by `rule all` only when no locus is blocked (home#535, home#536, DR-017). A dry run of `all` stops at the temporal-signal checkpoint, so it does not show the comparison: the decision is unit-tested instead (`tests/test_targets.py`). Dry run of 2026-12-14, before home#535: `all` for `cdv-smoke` listed nine jobs and no `publish`.
- Whether the DRT summary normally finishes before or after the Auspice build was not measured, and the multi-day replicate runtime is not recorded in any file in the repo. Resume and interruption behaviour beyond the `build_date` pinning (section 4.8) was not tested.
- `builds/cdv-smoke/20261113` is untracked. Only one JSON from it was read, and how far the build went is unchecked.
- The Snakemake behaviour of deleting a failed job's outputs is taken from code comments and from Snakemake's documented default, not reproduced.
- No single-run end-to-end evidence exists that a full build (CDV or BTV) completes. The README lists this as not done.
- The tool offers no estimate of compute, and no guidance in the repo on chain length per taxon. The BEAST step is the one that needs a cluster. Cluster profiles for it are not in the repo.
- `beast.py` is about 2000 lines and is named in `docs/PLAN-stages.md` as the next consolidation target. The one-way dependence on a manually installed BEAST 2 means a conda environment alone does not reproduce a build.
