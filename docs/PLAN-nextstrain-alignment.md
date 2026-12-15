# Plan: align wildphylo with Nextstrain repository conventions

Status: **proposed, nothing implemented.** Written 2026-12-14. The facts this
plan rests on are in `docs/research/nextstrain-conventions.md`, with a URL for
each claim; this file does not repeat them, it decides what to do about them.

Origin: a survey of how ten genomic-epidemiology groups actually use git
(Hodcroft, Bedford, Neher, Moncla, Rambaut, Hill, Huddleston, Hadfield, the
Grubaugh and Andersen labs). Two findings drive this plan. First, every recent
Nextstrain pathogen repo has the same top level, and a reader who knows one
knows where to look in all of them. Second, their commit hygiene is worse than
this repo's; what they have instead is git as a shared workspace, with most
commits landing in repos other people also commit to, through pull requests
someone else reads. So the collaboration items at the end are not filler. They
are the part with the largest return.

---

## 1. What "match the Nextstrain topology" can mean

There are three different things it could mean, and they have different costs.

| | Change | Cost | Gets you |
|---|---|---|---|
| A | Rename rules and config keys to Nextstrain's vocabulary, keep one Snakefile | One commit, no DAG change | A reader recognises the words, not the layout |
| B | Split the Snakefile into workflow directories at wildphylo's root | A release's worth of work; the `src/` package stays the library | `nextstrain build ingest` works; the layout reads like ebola's |
| C | Apply the full layout to the **pathogen** repos, leave wildphylo a package | Work per pathogen repo, starting with EEEV | The repos a reader actually arrives at look standard |

**Recommendation: C first, then B, and A falls out of both.**

The reason is in DR-011 and `docs/NEXTSTRAIN.md` §1. wildphylo is the pipeline;
the pathogen repo is the unit of citation and the thing with a community URL. A
reader who follows `nextstrain.org/community/batyanight/eeev-phylodynamics` back
to its source lands in the pathogen repo, not here. That repo is where the
conventions buy something, and it does not exist yet, so it costs nothing to
start it in the right shape. Retrofitting it later costs a republish.

B is still worth doing, for a reason that is not cosmetic: `nextstrain build`
and `nextstrain shell` only support subdirectory workflows when
`nextstrain-pathogen.yaml` is at the repo top level, and with it present they
resolve from either the top level or inside the workflow directory, mounting the
top level at `/nextstrain/build` in containerized runtimes (CLI 8.2.0). That is
the mechanism this repo's `nextstrain-pathogen.yaml` comment already gestures at
while the repo has no subdirectory workflows for it to apply to. Until B lands,
that file is aspirational.

### The conflict B has to resolve first

wildphylo ships its Snakefile **inside the wheel** (`pyproject.toml`
`package-data`, `wildphylo.workflow_path()`), and a pathogen repo pins a
wildphylo tag and includes it. Nextstrain's model is the opposite: the workflow
*is* the repo contents, and `nextstrain setup` downloads a ZIP of them
(`<name>@<version>=<url>`).

Both models answer "which version of the workflow produced this build". They
cannot both be the answer here. The choice:

- **B1. Keep the wheel as the unit.** `ingest/Snakefile` and the rest are thin
  files in wildphylo that `include:` the packaged rules. A pathogen repo keeps
  pinning `wildphylo==0.4.0` in its config. Nextstrain's own tooling sees a
  normal layout; the rules happen to live in `site-packages`.
- **B2. Move the workflow out of the package.** `ingest/`, `phylogenetic/` and
  their `rules/*.smk` become ordinary repo files; a pathogen repo gets them by
  `nextstrain setup wildphylo@v0.4.0=<GitHub tag ZIP>`, or by vendoring with
  `git subrepo` the way Nextstrain vendors `shared/`. The Python package
  shrinks to the library the rules call.

**Recommendation: B1.** B2 matches Nextstrain more exactly and is the wrong
trade here: a pinned pip dependency with a lockfile is a stronger provenance
claim than a vendored copy, the existing test suite imports the installed
package by design (`src` layout, see `docs/PLAN-stages.md`), and `git subrepo`
drift is a real maintenance cost Nextstrain absorbs because it has staff.
Record it as a DR either way, because it is exactly the kind of choice that
looks arbitrary in eighteen months.

### Where the stages go, and the one honest deviation

Nextstrain's triple is `ingest/`, `phylogenetic/`, `nextclade/`. wildphylo's
pipeline does not fit it, because the Bayesian half has no Nextstrain analogue.

| wildphylo stage | Workflow directory |
|---|---|
| fetch, curate, review gate | `ingest/` |
| align, QC, ML tree, temporal gate, congruence gate | `phylogenetic/` |
| subsample, BEAST xN, convergence gate, trait-signal gate, MCC | `phylodynamic/` |
| auspice, publish, comparison gate | `phylodynamic/` (the Auspice JSON is built from the MCC tree) |

`phylodynamic/` is wildphylo's own fourth name. The alternative is to fold it
into `phylogenetic/` and match the convention exactly, which is tempting and
wrong: that workflow runs for days, belongs on a cluster, and needs its own
Snakemake profile and its own CI treatment (the scheduled rebuild deliberately
stops at the temporal gate because a 10^8-state chain does not belong in a
GitHub runner). A reader arriving from a Nextstrain repo will expect two
directories and find three; the README and the DR say why in two sentences, and
that is a better outcome than a `phylogenetic/` that silently means something
different here than everywhere else.

No `nextclade/`. wildphylo has no Nextclade dataset and should not pretend to.

The same reasoning applies to configuration. Nextstrain puts
`defaults/config.yaml` in each workflow directory; wildphylo has one
`config/pathogen/<name>.yaml` covering the whole pipeline, and splitting it into
three would mean a clock prior and a host map living in different files from
each other. Keep one config per pathogen, have each workflow read it, and say
so in the DR.

---

## 2. Comparison: the guide against this repo

From `docs/research/nextstrain-conventions.md` §1, §6 and §9. "Live repos" is
what ebola, avian-flu and rsv share; the template and the live repos do not
agree, and where they differ the live repos are the better guide to what a
reader expects.

| Guide / live repos | wildphylo today | Action |
|---|---|---|
| `nextstrain-pathogen.yaml` at top level | present, with a comment saying this is the pipeline not a pathogen repo | Keep. Add `workflows:` registration when B lands |
| `ingest/` with `Snakefile`, `rules/*.smk`, `defaults/`, `build-configs/` | one `src/wildphylo/workflow/Snakefile` (~700 lines) | B |
| `phylogenetic/` likewise, plus `example_data/` | no example data; `cdv-smoke` config is the smoke fixture | B, and promote `cdv-smoke` to `example_data/` |
| `nextclade/` | none | Not applicable, say so in the README |
| `shared/` for cross-workflow data, `shared/vendored/` by `git subrepo` | `config/host_groups.tsv`, `lineage_references.tsv`, `vaccine_strains.txt` at `config/` root | Move to `shared/` under B. No vendoring: wildphylo has no upstream to vendor from |
| `CHANGELOG.md`, dated entries, newest first | none | Issue #5 |
| `.pre-commit-config.yaml` | none; ruff and mypy run in CI only | Issue #6 |
| `.github/workflows/ci.yaml` running `example_data` on every PR | `ci.yml` runs pytest, config validation, a Snakemake dry run per pathogen, ruff and mypy | Already stronger. Add an actual example-data run under B |
| scheduled `ingest.yaml` / `phylogenetic.yaml` that commit their output | `rebuild.yml`, monthly, accession-gated (DR-004), commits provenance and QC | Already done, and better gated than theirs |
| `.gitattributes` | absent | Add with B (mark FASTA/TSV fixtures, keep diffs sane) |
| No releases or tags on build repos; releases on tools | version in `pyproject.toml`, tags, no published releases | Issue #7: wildphylo is a tool, so it tags **and** publishes releases |
| README names the data source, links its use terms, asks readers to cite submitters | README has none of this | Issue #8, before the EEEV build ships |
| `CLAUDE.md` of invariants under ~150 lines, history in a separate `DIARY.md` | `CLAUDE.md` at 73 lines, no diary | Watch it; split when it grows past ~120 |

Three rows are worth saying out loud because they cut the other way. This
repo's CI is more thorough than any surveyed pathogen repo's. Its rebuild
automation is gated on new accessions, which none of theirs is. And its commit
messages are longer and more often explained than all ten accounts surveyed.
The gap is not rigour. It is the shape a stranger can navigate, and
collaboration.

---

## 3. Work, in order

Hygiene first, because it is cheap and does not touch the DAG. Then the EEEV
pathogen repo in the conventional layout, so it is born in the right shape.
Then the EEEV Q1 extension, which is the only item here that produces a
scientific result. wildphylo's own workflow split comes last; see open question
2 for why it is not a prerequisite for anything. The EEEV build itself (issue
#2) is not blocked by any of this and should not wait for it.

### Phase 1: the four open issues (days, no DAG change)

Each is already filed. Order matters only in that #6 will reformat files, so it
goes last of the three mechanical ones.

1. **#5, dated `CHANGELOG.md`.** Ebola's format exactly: an `H2` year heading,
   newest-first bullets, `DD Month YYYY: <component> - <text>` with zero-padded
   day and full month name. Components are wildphylo's stage names, so an entry
   reads `04 December 2026: curate - ...`. Back-fill to v0.2.0 from the git log
   and the DR records. Copy ebola's best habit: an entry about a config value
   says what to set to restore the previous behaviour.
   *Check:* every config-key change since v0.2.0 that would alter a build's
   output has an entry.

2. **#8, data use and acknowledgement in the README.** Modelled on
   `hodcroftlab/andv`: name the data source, link its use terms, ask readers to
   cite the labs that generated the sequences and not to scoop unpublished
   work. For wildphylo the source is GenBank, so the terms are NCBI's, and the
   text belongs in the README *and* in the generated Auspice description, where
   Nextstrain builds carry it into the view. Do this before the EEEV build
   ships, not after: EEEV sequences come from state arbovirus programmes that
   deserve naming.
   *Check:* a reader of the Auspice page, not just of the repo, sees the
   acknowledgement.

3. **#7, publish GitHub releases.** wildphylo is a tool, so it follows the tool
   convention: tag and publish. Back-fill v0.2.0, v0.2.1, v0.3.0 from the
   changelog, then make it part of the release step. A pathogen repo pinning
   `wildphylo==0.3.0` can then point a reader at release notes rather than a
   bare tag.
   *Check:* `gh release list -R batyanight/wildphylo` shows every tag, each with
   notes drawn from the changelog.

4. **#6, pre-commit hooks.** The template's set, with current revisions rather
   than its stale ones, plus ruff, which the template already includes, so
   wildphylo's existing ruff configuration is the hook's configuration and
   nothing needs reconciling. Keep the template's `exclude` pattern: hooks must
   not touch `.tsv`, `.fasta` or `.gb`, because `end-of-file-fixer` on a FASTA
   is a silent data edit, and this repo has FASTA fixtures under `tests/`.
   Add `.github/workflows/pre-commit.yaml`.
   *Check:* `pre-commit run --all-files` is clean, and `git diff` after the
   first run touched no file under `tests/fixtures/` or `builds/`.

### Phase 2: topology in the pathogen repo (option C)

Do this as part of creating `eeev-phylodynamics`, which issue #2 needs anyway.
Give it the live-repo layout, not the template's:

```
eeev-phylodynamics/
  nextstrain-pathogen.yaml
  ingest/          thin: config + the wildphylo ingest workflow
  phylogenetic/
    defaults/      config.yaml, auspice-config_eeev_host.json,
                   description_eeev_host.md, exclude_*.txt, include_*.txt,
                   lat_longs.tsv
    example_data/
  auspice/         served datasets, stable names, no dates
  narratives/
  builds/<date>/   archived, never served
  shared/
  CHANGELOG.md  README.md  .pre-commit-config.yaml
```

Ebola's `defaults/` naming is the convention to copy:
`<kind>_<virus>_<build>.<ext>`, one Auspice config and one description per
build. That is `docs/NEXTSTRAIN.md` §5's argument, already implemented by
someone else, so use their spelling rather than inventing one.

Two traps from the research note, both cheap to get wrong and expensive to fix:

- A repo whose default branch is `main` does **not** serve at its bare community
  URL. It is `nextstrain.org/community/batyanight/eeev-phylodynamics@main`
  unless the default branch is `master`, which this user's conventions forbid.
  Decide the canonical URL once, put it in the README, and never change it.
- `auspice/<REPO>.json` is what makes the bare URL resolve to something instead
  of a dataset list. Pick the default dataset before the first publish.

*Check:* the community URL loads a dataset, the Auspice page shows a generated
description with the pipeline version and config hash, and
`nextstrain build phylogenetic` runs from the repo top level.

### Phase 3: topology in wildphylo (option B1), as v0.4.0

Last, and optional in the sense that nothing else waits on it (open question 2).
What it buys is `nextstrain build ingest` working in this repo and a layout a
contributor recognises; what it costs is a release's worth of work moving files
the test suite imports.

1. DR-015: the workflow directory split, the `phylodynamic/` deviation, the
   single-config-per-pathogen deviation, and B1 against B2. Write it first; it
   is the thing a reader will ask about.
2. Create `ingest/`, `phylogenetic/`, `phylodynamic/`, each with a `Snakefile`
   that includes the packaged rules, a `README.md`, and `build-configs/ci/`.
3. Split `src/wildphylo/workflow/Snakefile` into `rules/*.smk` modules named for
   the stages, keeping them inside the package. Ebola's names are the model:
   `fetch.smk`, `curate.smk`, `construct_phylogeny.smk`, `export.smk`.
4. Move `config/host_groups*.tsv`, `lineage_references.tsv` and
   `vaccine_strains.txt` to `shared/`.
5. Promote `cdv-smoke` to `phylogenetic/example_data/` and have `ci.yaml` run
   the example build on every PR, which is the one CI habit the live repos have
   and this repo does not.
6. Add `workflows:` registration to `nextstrain-pathogen.yaml` and
   `.gitattributes`.

*Check:* `nextstrain build ingest` and `cd phylogenetic && nextstrain build .`
both work; `pytest` passes; the Snakemake dry run for every shipped config still
resolves. Run the **full** suite after the rename, not a subset: a stage name
that becomes a module name can collide with a local variable, and that failure
surfaces nowhere else.

### Phase 4: habits

These have no issues and need none.

- **Commit subjects.** A scope prefix and 72 characters. This repo already does
  the prefix sometimes (`docs:`, `cdv-smoke:`); make it every commit, using
  stage names from `GLOSSARY.md` so the log reads by pipeline stage. Subjects
  here run long and some in `allometra-dev` pass 150 characters; the detail
  moves to the body, which is already written every time. A `commit-msg` hook
  can enforce the length, and that is the cheapest half of issue #6 to extend.
- **Machines commit data, people commit code.** Already true here:
  `rebuild.yml` commits provenance and QC under the bot identity. Keep it that
  way in the pathogen repos, so human commits stay readable.
- **`CLAUDE.md` and `DIARY.md`.** Bedford's 2026 repos keep invariants and traps
  in `CLAUDE.md` under about 150 lines, and what happened and why in a
  newest-first `DIARY.md` with measured numbers and hashes. wildphylo's
  `CLAUDE.md` is 73 lines and currently fine. The split is worth making when it
  passes about 120, and the natural first diary entries are the EEEV probe
  numbers, which are already scattered across issue #2 and DR-012.
- **One repo per paper.** When the capstone is written, the EEEV repo *is* the
  methods supplement: manuscript source, Snakefile and notebooks together, the
  way `blab/cartography` does it. Decide that now so the analysis is not split
  across two repos later.
- **A first outside pull request.** The highest-return item in the whole plan
  and the only one that is not under this user's own control. A fix or a
  host-map addition to `nextstrain/avian-flu`, or to a pathogen repo wildphylo
  consumes. Their `CONTRIBUTING` and their PR review are where the conventions
  are actually taught, and one merged PR teaches more of their workflow than
  any amount of tidying here. `nextstrain/avian-flu` is the closest thing in
  the surveyed set to a shared wildlife-pathogen repo: Bedford, Moncla,
  Huddleston and Hadfield all commit to it.

---

## 4. What this plan does not do

- No Nextclade dataset. wildphylo has no reference set to build one from.
- No `git subrepo` vendoring. There is no upstream to vendor; `shared/` here is
  wildphylo's own data, not a copy of `nextstrain/shared`.
- No move of the Bayesian half into `phylogenetic/` to match the convention
  exactly. See §1.
- No change to DR-011. Analysis configs stay in the pathogen repos; this plan
  changes where the *workflow* lives, not where the *analysis* lives.
- No renaming of `builds/` to match anyone. The archive-versus-served split in
  `docs/NEXTSTRAIN.md` §6 is already right and is not a Nextstrain convention
  either way.

## 5. Open questions

1. Does `nextstrain.org` index community repos from `nextstrain-pathogen.yaml`?
   Unknown (research note §10). It affects whether the EEEV repo's file needs
   full metadata or can stay nearly empty.
2. ~~Phase 3 before or after the EEEV Q1 extension?~~ **Resolved 2026-12-14:
   Q1 first, Phase 3 last.** The overlap this question assumed is not there.
   Phase 3 moves Snakemake rules and directory layout; Q1's five blockers
   (`curate` emitting a named trait column, the `division` parser and its
   county-to-state mapping, the `config.py:392` validator, the `beastxml` trait
   block, `subsample.strata`) are all in the Python library and the config
   schema. The only collision is a `lat_longs.tsv` for US divisions landing in
   `config/` and later moving to `shared/`.

   The correction that matters more: **Phase 2 does not depend on Phase 3.** A
   pathogen repo's `phylogenetic/Snakefile` can include the packaged Snakefile
   through `wildphylo.workflow_path()` as it stands, so the conventional layout
   a reader arrives at needs nothing from wildphylo's internals. That demotes
   Phase 3 from a prerequisite to the lowest-value item here: what it buys is
   `nextstrain build ingest` working in this repo, which serves the development
   loop rather than any reader.

   Order: Phase 1, Phase 2 with the EEEV repo, Q1, Phase 3 when the churn is
   free. Revisit only if the Q2 metadata probe shows Q1 needs new Snakemake
   *rules* rather than changes inside existing steps, in which case those rules
   would be written into a file Phase 3 is about to shatter and the split is
   cheaper first.
3. Should `cdv-phylodynamics` get the same treatment? It is parked, and it has a
   published community URL that must keep working. Probably not until it is
   unparked.
