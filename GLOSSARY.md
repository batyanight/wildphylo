# Glossary

One line per term. These are the words used in code, config keys, commit
messages and conversation. If a concept is missing, add it here before naming
it anywhere else.

## Pipeline

- **pathogen config** — the YAML `<id>.yaml` that holds everything pathogen-specific; code holds nothing pathogen-specific. Lives in the pathogen repo, except the template, `cdv-smoke` and pathogens without a repo yet, which live in `config/pathogen/`.
- **build** — one dated run of the workflow for one pathogen config; lives in `builds/<id>/<YYYYMMDD>/`. The newest date is the current build.
- **build date** — the `YYYYMMDD` stamp of a build; pinned with `--config build_date=` to resume or reproduce.
- **build layout** — the one place (`wildphylo.layout.BuildLayout`) that says where each file of a build goes, by stage, under `builds/<id>/<YYYYMMDD>/`. The Snakefile and steps ask it for paths; none assemble their own.
- **stage** — one of the nine top-level CLI subcommand groups: fetch, curate, align, tree, gates, beast, auspice, publish, config. Each has defined inputs and outputs. `config` validates pathogen configs and runs outside a build. The other eight are not one fixed sequence: `gates temporal` runs before `beast`, while `gates convergence`, `trait-signal` and `drt` read BEAST output and run after it, and `gates compare` runs inside `publish`.
- **step** — a subcommand within a stage (e.g. `gates convergence`).
- **gate** — a step that inspects data and returns a verdict; a failing verdict stops the run only where the caller acts on it: `gates temporal`, `trait-signal` and `drt` exit 0 on a fail (unless `--exit-nonzero-on-fail`) so the report survives, and the Snakefile does the stopping. Gates: review (`curate review`), temporal, congruence, convergence, trait-signal, drt, compare (all `gates ...` except review).
- **preflight** — `wildphylo.preflight`: the check a step runs on its inputs and settings before it works; returns pass, warn or refuse. A gate judges a result, a preflight judges whether the step may start.
- **validate** — `config validate`: checks a pathogen config before any download; errors exit non-zero, warnings only with `--strict`.
- **check-updates** — `publish check-updates`: counts new GenBank records against the last build and says whether the scheduled rebuild should run.
- **step arguments** — `wildphylo.stepargs`: resolves `--build-dir`, `--config` and `--locus` to paths. An explicit flag beats the layout or config, which beats the legacy default.
- **log file** — `--log PATH` on a step; mirrors the console log to a file (`wildphylo.logfile`).
- **verdict** — a gate's result: `pass`, `warn` or `fail`.
- **checks** — the structured list of named checks and their verdicts written by a step to `checks.json`.
- **provenance** — the `provenance.json` record of what a build asked for and got: query, counts, versions, config hash.
- **audit trail** — the subset of build outputs tracked in git: provenance, accession snapshots, QC and temporal reports, clade summaries, build comparison.
- **smoke build** — a tiny config (`cdv-smoke`) used to run the whole workflow quickly as a test.
- **capped fetch** — a fetch limited by `fetch.max_records` to the first N records NCBI returns; a smoke dataset, never an analysis.

## Data

- **accession** — a GenBank nucleotide accession; the unit of fetch.
- **accession snapshot** — the `raw/*.acc` list of accessions a build fetched.
- **record** — one GenBank entry with its sequence and metadata.
- **locus** — the gene or region analysed (CDV: H, hemagglutinin). Set in `locus.*` for an unsegmented pathogen, or as one entry of `loci` per segment for a segmented one; a config has exactly one of the two.
- **analysed locus** — a `loci` entry with `analyse: true`; only these go through the full pipeline.
- **whole-genome locus** — specified in DR-013 as a `locus` block with `whole_genome: true`. No code reads `whole_genome` yet, so this is a decision, not a feature.
- **coordinate reference** — the accession whose CDS defines amino-acid numbering for the locus.
- **metadata** — the per-sequence table: accession, date, host, country, lineage, flags.
- **curation** — turning fetched records into clean metadata and sequences; writes `needs_review.tsv`.
- **needs_review** — rows curation could not resolve (ambiguous host, bad date). The review gate refuses to proceed while non-empty.
- **host** — the organism a sequence was sampled from, as reported. For a vector-borne pathogen this can be a vector; see vector policy.
- **host group** — the normalised host category in the metadata column `host_group`, from the table named in `hosts.table` (CDV: `config/host_groups.tsv`; examples procyonid, wild_canid).
- **wild group** — a host group counted as wildlife in `hosts.wild_groups`.
- **reservoir candidate** — a host group hypothesised to maintain the virus (the config key `hosts.reservoir_candidates` was removed 2026-12-30 under DR-016: nothing read it).
- **min group size** — `hosts.min_group_size`: the smallest host group allowed to become a trait state (default 5 in preflight).
- **vector policy** — `hosts.vector_policy`: how vector-derived sequences enter the trait analysis: `exclude`, `state` or `annotate`; the default is `annotate` (DR-006): vector sequences stay in the tree and add no host transitions.
- **vector state** — a trait state for a vector group. EEEV uses three by exception (DR-012): `vector_ornithophilic`, `vector_bridge`, and `vector_other`, which stays annotated outside the trait analysis. Not inherited by other vector-borne pathogens.
- **enzootic cycle** — the transmission cycle that maintains a pathogen in its natural hosts between outbreaks (EEEV: passerines and Culiseta melanura). EEEV only.
- **bridge vector** — a vector that feeds on both the maintenance hosts and other hosts, so carries the pathogen out of the enzootic cycle (EEEV: Coquillettidia perturbans, Aedes spp.). Its own vector state under DR-012. EEEV only.
- **spillover** — transmission out of the enzootic cycle into a dead-end host (EEEV: equid, human, ratite). EEEV only.
- **dead-end host** — a host that does not transmit onward (EEEV: every mammalian host, and ratites). EEEV only. The config key `reservoir_candidates` was removed under DR-016 on 2026-12-30, so nothing in a config records that EEEV has only avian reservoirs; that intent lives in the EEEV design (`docs/SPEC-eeev.md`) and in `hosts.wild_groups`.
- **vaccine strain** — a sequence matching the file named in `exclude.vaccine_patterns_file` (CDV: `config/vaccine_strains.txt`); excluded.
- **lab passaged** — a sequence derived from cell-culture passage; excluded when `exclude.lab_passaged` is true.
- **lineage** — a named genotype or clade-level label assigned by placement against lineage references (CDV: America-2).
- **lineage reference** — a published accession anchoring a lineage (CDV: `config/lineage_references.tsv`).
- **anchor** — a reference sequence admitted by `references.include_as_anchors`: present in the alignment and tree (to label lineages, or as an outgroup to root), excluded from the root-to-tip regression, the subsample and the trait analysis (`load_reference_anchors` in `curate.py`), and from the clock calibration (DR-014).
- **outgroup** — an anchor from a sibling species, chosen deliberately and pinned (EEEV: Madariaga virus, taxid 1440170, DR-014).
- **clade** — a monophyletic group cut from the ML tree for analysis (e.g. clade 3).
- **clade cut** — `tree clades`: cuts the ML tree into clades and tests each for temporal signal.
- **segment** — one genome segment of a segmented pathogen; each is aligned and treed separately. In config a segment is a `loci` entry; the `segments` block holds the cross-segment rules.
- **isolate key** — `segments.isolate_key`: the metadata field that ties one isolate's segments together.
- **reassortant threshold** — `segments.reassortant_threshold`: the cutoff on a taxon's reassortment score (1 minus its mean neighbour-set similarity across segment trees); a taxon scoring at or above it is flagged as a reassortant candidate. Default 0.6.
- **reassortment screen** — `find_reassortant_candidates`: scores each taxon by how unstable its neighbours are across segment trees. A screen, not a test; a poorly resolved segment also scores high.
- **collapse support** — `segments.collapse_support`: splits below this support are collapsed before topologies are compared.
- **UFboot** — ultrafast bootstrap support (IQ-TREE `-B`, config `tree.ufboot`). The number the pipeline reads as a node's support when a label carries both measures (DR-019).
- **SH-aLRT** — the Shimodaira-Hasegawa approximate likelihood-ratio test support (IQ-TREE `--alrt`, config `tree.alrt`). Written next to UFboot but never thresholded by the pipeline (DR-019).
- **combined support label** — IQ-TREE's internal node label `SH-aLRT/UFboot` (for example `87.5/95`), written when both measures are on. The pipeline reads its second number, the UFboot value (DR-019). A label that is neither a number nor `number/number` is not support.
- **concatenation** — joining segment alignments; `segments.concatenate` is `never`, `if_congruent` or `always`.
- **division** — US state, in GenBank geo terms; a value for `nextstrain.geo_resolutions`. EEEV only; nothing parses it out of records yet.

## Dates

- **collection date** — the sampling date parsed from the record.
- **imprecise date** — a collection date given to year or month only.
- **date policy** — how imprecise dates are handled: `midpoint` or `interval` (`exclude` is refused until something implements it, DR-022). The config key is `dates.imprecise_date_policy` (default `midpoint`), and a `loci[].imprecise_date_policy` overrides it for that locus; `wildphylo.datepolicy` chooses between midpoint and interval from the data, and the config value is what runs.
- **date interval** — the (earliest, latest) bounds of an imprecise date, sampled in BEAST under the `interval` policy.
- **most recent sample** — the latest collection date; sets the time axis origin.

## Alignment and tree

- **alignment** — the MAFFT output for a locus, after QC.
- **alignment QC** — per-sequence gap, ambiguity and identity-to-consensus checks.
- **ML tree** — the IQ-TREE maximum-likelihood tree.
- **root-to-tip (RTT)** — regression of tip divergence on date; its slope is the measured clock rate.
- **temporal signal** — whether dates explain divergence: RTT R², date-shuffling permutation p, span and concentration.
- **concentration** — the largest fraction of tips falling in any 10-year window (the check reads a build as weak above 0.75, a constant in the code that is not configurable; the key `temporal_signal.max_concentration` was removed under DR-016). A high value means the dates come from few sampling periods, which DR-012 reads as a surveillance-design result.
- **date shuffling** — permuting dates across tips to get a null RTT distribution. Not the DRT.
- **congruence** — agreement between per-segment tree topologies; the congruence gate refuses concatenation when they disagree.
- **reassortant** — a taxon whose segments have different histories; excluded from trait analysis.
- **ratite** — emu, ostrich, rhea: farmed birds with EEEV outbreaks; birds, but dead-end hosts, not enzootic hosts. EEEV only.
- **entropy** — per-site Shannon entropy of the alignment, exported as an Auspice colouring.

## Subsampling

- **subsample** — the stratified subset of sequences that goes to BEAST. Made by `beast subsample`.
- **stratum** — one cell of the subsampling grid (clade × host group × year bin, per `beast.py`). The template lists `subsample.strata`, but no code reads that key, so the grid is fixed in code. Within a stratum, tips are ranked best-first.
- **cap** — the maximum sequences kept per stratum.

## BEAST

- **BEAST XML** — the generated BEAST 2 input; embeds the alignment.
- **clock rate prior** — the prior on substitution rate, from `beast.clock_rate_prior`, sanity-checked against the RTT slope.
- **chain** — one MCMC run; `beast.n_chains` chains with distinct seeds.
- **seed** — the random seed of a chain; part of its output path.
- **chain length** — number of MCMC states.
- **burn-in** — the leading fraction of states discarded.
- **ESS** — effective sample size of a logged parameter.
- **BEAST log** — a chain's `.log`; read by `wildphylo.beastlog` for ESS and HPD, shared by the convergence and DRT gates.
- **HPD** — highest posterior density interval of a logged parameter.
- **convergence** — all ESS above `beast.min_ess` and between-chain agreement; checked by the convergence gate.
- **MCC tree** — the maximum-clade-credibility summary tree. All tree files are read by `wildphylo.newick`.
- **discrete trait analysis (DTA)** — reconstruction of trait-state transitions on the tree; config block `beast.discrete_trait`. "Trait analysis" is the short form.
- **trait** — the discrete character reconstructed on the tree; set by `beast.discrete_trait.trait`, normally `host_group`.
- **trait state (DTA state)** — one category of the trait, from `hosts.dta_states`, which merges host groups (and, under DR-012, vector states) into the states BEAST sees. A host group absent from `dta_states` is excluded from the trait analysis. README prints `[trait_states]` for the same check; the config key is `dta_states`.
- **clock rate source** — `beast.clock_rate_source` (also per locus): the citation for a set clock rate prior; required whenever the prior is set.
- **BSSVS** — Bayesian stochastic search variable selection on transition rates.
- **trait signal** — whether trait is associated with the phylogeny (association index, parsimony score vs tip-shuffled null); checked by the `trait-signal` gate; `beast.discrete_trait.on_no_signal` is `stop` or `warn`.
- **jump** — one inferred trait transition on a branch.
- **jump history** — the table of jumps across the posterior, summarised per source→sink pair (two trait states, not the source-sink regions below).
- **source-sink** — a pair of regions where one persistently seeds the other (EEEV: Florida source, Northeast re-seeded sink; Tan et al. 2018). EEEV spec vocabulary.
- **state through time** — the posterior proportion of lineages in each trait state per year.
- **date randomisation test (DRT)** — rerunning BEAST with dates permuted; the real-data rate must lie outside the randomised rates.

## Nextstrain

- **Auspice dataset** — the JSON under `auspice/` that nextstrain.org renders.
- **dataset name** — the JSON filename; determines the URL. Never contains a date.
- **description** — the Markdown under the tree, generated from gate verdicts and provenance.
- **colouring** — an Auspice colour-by field (host group, lineage, entropy).
- **build comparison** — the diff of the current build against the previous: sequence loss, TMRCA shift, verdict changes.
- **TMRCA** — time to the most recent common ancestor of a tree or clade, in calendar years.
- **regression** — a build comparison alert (not the root-to-tip regression); a regression until explained.
- **publish** — the stage that runs the comparison gate (`gates compare`) and copies the Auspice dataset to the pathogen repo (`publish dataset`).
- **pathogen repo** — the per-pathogen GitHub repo (e.g. cdv-phylodynamics) that holds config, audit trail and the served Auspice dataset.
