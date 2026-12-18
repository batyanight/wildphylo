# wildphylo

**A config-driven phylodynamics pipeline for wildlife disease.**

Point it at a taxon. It curates public sequence data, tests whether that data
can support the analysis you are about to run, and refuses to proceed when it
cannot.

> **Status: early.** The library layer, the gates and the test suite are done
> and CI-verified. The acquisition and Nextstrain ends are being ported from
> the CDV implementation. See [Status](#status).

---

## What this is for

Most phylodynamics failures are not crashes. They are runs that complete and
return a plausible number from a wrong premise:

- a clock prior copied from a different virus
- a time axis silently inverted
- a host label that matched a substring of a longer word
- a trait model with more transition rates than observed transitions
- a TMRCA extrapolated from a decade of sampling and reported to the year

This pipeline is built around gates that catch those before compute is spent,
not after results are published.

## Pipeline

```
fetch → curate → [REVIEW GATE] → align → QC → ML tree → [TEMPORAL GATE]
                                                              ├─ fail → stop
                                                              └─ pass ↓
              [CONGRUENCE GATE, segmented pathogens only] → subsample
                            → BEAST ×N seeds → [CONVERGENCE GATE]
                     → [TRAIT SIGNAL GATE, discrete-trait analyses only]
                            → MCC → Auspice → [COMPARISON GATE] → publish
```

**Review gate**: refuses while `needs_review.tsv` is non-empty. Ambiguous host
labels are the *input* to the host-transition analysis, not a detail.

**Temporal gate**: automated root-to-tip regression, date-shuffling
permutation test, and sampling-design diagnostics. On `fail` the Bayesian branch
is not scheduled at all. Replaces the manual TempEst step a user could skip.

**Congruence gate**: for segmented genomes, compares segment topologies and
refuses concatenation when histories are decoupled. Localises incongruence to
individual taxa, so reassortants can be excluded from the trait analysis rather
than generating host transitions that reflect reassortment instead of
transmission.

**Convergence gate**: ESS and between-chain agreement, checked automatically
before any number is reported. A single chain can have every ESS in the
thousands while sitting in a region of parameter space the other chain never
visits; ESS alone cannot see that.

**Trait signal gate**: a discrete-trait analysis always returns a transition
table, whether or not host is associated with the phylogeny at all. This
shuffles the host labels across the tips of the posterior trees already sampled
and asks whether the real labelling is more clustered than chance. Minutes on
existing files. Without it, an unsupported transition table reaches publication
looking identical to a supported one.

**Comparison gate**: every rebuild is compared against the previous one. A lost
sequence or a TMRCA that moved is a curation regression until proven otherwise.

## Quick start

```bash
git clone https://github.com/batyanight/wildphylo.git
cd wildphylo
conda env create -f environment.yml
conda activate wildphylo
pip install -e ".[dev]"
pytest

# dry run validates the config before anything downloads
snakemake -s src/wildphylo/workflow/Snakefile --configfile config/pathogen/cdv-smoke.yaml --cores 8 -n
```

## Adding a pathogen

```bash
cp config/pathogen/_template.yaml config/pathogen/myvirus.yaml
```

Everything pathogen-specific lives in that one file: taxid, locus aliases, date
plausibility bounds, host table, trait-state map, clock prior, subsampling
strata, Nextstrain metadata. The template fails validation until you replace the
placeholder taxid, so it cannot be run unedited.

Once a pathogen has an analysis, its config moves to that pathogen's own
repository (see [DR-011](docs/DECISIONS.md)); wildphylo ships only the
template, its own smoke config and configs for pathogens without a repo yet:

| | Genome | Exercises |
|---|---|---|
| `cdv-smoke.yaml` | ssRNA(−), unsegmented | the pipeline's smoke fixture: a tiny CDV build that runs the whole workflow quickly. The CDV analysis configs live in cdv-phylodynamics |
| `btv.yaml` | dsRNA, 10 segments | per-segment clocks and date policies, reassortment screening, vector-borne transmission, serotype structure |

`tests/fixtures/configs/` holds frozen copies of the CDV analysis configs. They
exist so the tests have realistic configs to run against, not to be built from.

## Some things the validator catches

Run against a real config, `wildphylo config validate` reports:

```
[trait_states] OK (0E 1W)
  note  5 trait states -> 10 symmetric rates, 162 tips
[clock_prior] OK (0E 0W)
  note  prior 7.460e-04 vs measured root-to-tip slope 8.540e-04 (ratio 0.87)

host table: line 109 'sea lion' -> pinniped is shadowed by line 65 'lion'
  -> wild_felid; move the specific rule above the general one
```

That last one is a real bug found in a real host table: `sea lion` was
unreachable, so a pinniped would have entered the tree as *Panthera leo*.

A clock prior disagreeing with the measured root-to-tip slope by more than 10×
is a hard error, not a warning. That is what a rate copied from the wrong
pathogen looks like.

## Repository layout

```
src/wildphylo/workflow/Snakefile
                             the DAG; gates are Snakemake checkpoints. Every
                             rule calls `wildphylo <stage> <step>`
config/pathogen/*.yaml       template, smoke config, pathogens without a repo yet
tests/fixtures/configs/      CDV analysis configs, frozen as test fixtures
config/host_groups_*.tsv     host normalisation tables
src/wildphylo/
  cli.py                     the `wildphylo` command: one subparser per stage
  stages/                    one module per stage, one step per subcommand
    fetch.py                 records
    curate.py                metadata, review (gate)
    align.py                 qc
    tree.py                  clades
    gates.py                 temporal, congruence, convergence, trait-signal, drt, compare
    beast.py                 subsample, xml, jumps, state-through-time
    auspice.py               dataset, entropy
    publish.py               dataset, check-updates
    config.py                validate
  beastxml.py                BEAST model blocks: tree priors, clocks, tip dates
  config.py                  config loading and validation
  dates.py                   date parsing; never raises on malformed input
  hosts.py                   word-boundary matching + shadowing audit
  temporal.py                root-to-tip, permutation test, verdict
  beastlog.py                BEAST .log reader, ESS, HPD, overlap
  newick.py                  the one annotated-Newick / NEXUS parser: node lists
                             with annotations, and topology arrays
  traitsignal.py             statistics only (AI, parsimony score, MC; tip-label
                             randomisation) on newick's topology arrays
  logfile.py                 mirror a step's log output to a file
  datepolicy.py              midpoint vs interval, decided per dataset
  segments.py                congruence screening and reassortment localisation
  preflight.py               per-step verification
tests/                       fixture-based pytest suite
GLOSSARY.md                  the terms used in code, config and commits
docs/DECISIONS.md            why each default is what it is
docs/NEXTSTRAIN.md           organising many builds without chaos
docs/PLAN-stages.md          the stage-CLI restructuring and its decisions
```

## Documentation

- **[docs/DECISIONS.md](docs/DECISIONS.md)**: decision records. Each one states
  the choice, the justification, what the alternative costs, and the pitfalls of
  what was chosen. Written so it can be cited in a methods section.
- **[docs/NEXTSTRAIN.md](docs/NEXTSTRAIN.md)**: one repo per pathogen, dataset
  naming, staging vs published, generated descriptions, archiving.
- **[docs/PLAN-stages.md](docs/PLAN-stages.md)**: the stage-CLI layout, the
  decisions behind it, and what is still open.
- **[GLOSSARY.md](GLOSSARY.md)**: the terms used in code, config and commits.
- **[CONTRIBUTING.md](CONTRIBUTING.md)**: setup, testing conventions.

## Status

Done and CI-verified:

- [x] Config schema and validation, single-locus and segmented
- [x] Hardened date parsing with plausibility bounds
- [x] Host matching with shadowing audit
- [x] Temporal-signal gate with permutation test and inverted-axis detection
- [x] Per-dataset date-policy recommendation
- [x] Segment congruence and reassortment screening
- [x] Per-step preflight verification
- [x] Snakemake DAG with runtime gating, fanning out per locus
      (CDV schedules 9 jobs; BTV 18, across its 3 analysed segments)
- [x] CI: tests on two Python versions, config validation, DAG dry run

Every step is a `wildphylo <stage> <step>` subcommand (`wildphylo --help`), the
Snakefile calls nothing else, and the test suite runs each step on fixture data.

- [ ] End-to-end run on CDV, then BTV

## Data

Sequences and metadata come from public sequence databases. Which source a
build uses is set in its pathogen config, and the accession list of every build
is recorded in `provenance.json`, so what a result rests on can be read off the
build rather than inferred.

| Source | Used by | Terms |
| --- | --- | --- |
| GenBank / INSDC (NCBI Nucleotide, via Entrez Direct) | CDV, BTV, EEEV | No data use terms. INSDC records are unrestricted, which is not the same as unattributed; see the acknowledgement below. |
| NCBI Taxonomy and NCBI Datasets | every build, for taxids and reference genomes | No data use terms. |
| Pathoplexus | candidate for EEEV, not yet wired in | Per-record. Open-use records carry none; restricted-use records require that submitters be contacted for collaboration before publication, and those terms travel with the record. A build that includes them must say so here. |

If a build draws on a restricted-use source, that constraint belongs in this
table and in the build's own README before any result from it is shared.

### Acknowledgement of originating and submitting laboratories

These analyses would not exist without the laboratories that collected the
samples, generated the sequences and submitted them to public databases, often
years before anyone asked a phylodynamic question of them. Sequence data is
not a free input: it is someone's fieldwork and someone's bench time.

If you publish on a build from this pipeline, read the submitting laboratories
off the build's accession list (`provenance.json`) and acknowledge them, cite
the publications associated with the sequences you relied on, and contact the
submitting laboratories of any sequence that is central to your conclusions
before you publish, so that the people who generated the data can be part of
the work built on it. Where a source's terms require that contact, it is a
condition and not a courtesy.

This follows the practice of the
[Hodcroft lab's build repositories](https://github.com/hodcroftlab/andv) and
Nextstrain's builds, which carry the same acknowledgement in the Auspice
dataset description.

## Acknowledgements

Substantial parts of this repository (the gate architecture, the library
layer, the test suite, the decision records and the BTV config) were drafted
with Claude (Anthropic) in an extended back-and-forth with the author, who
specified the requirements, chose the design direction, and is responsible for
the scientific content.

Recorded here rather than in `CITATION.cff` because authorship carries
accountability for the work, which a model cannot hold; most publishers
(ICMJE, COPE, Nature, Science) say so explicitly. If you reuse this code and
that provenance matters to you, cite the repository and read this section.

## Citation

See [CITATION.cff](CITATION.cff). MIT licensed.

Built from [cdv-phylodynamics](https://github.com/batyanight/cdv-phylodynamics),
which remains the CDV pathogen repository.

## Author

Batya Nightingale, [ORCID 0000-0002-0706-8951](https://orcid.org/0000-0002-0706-8951)
