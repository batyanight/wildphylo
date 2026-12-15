# Nextstrain pathogen repository conventions

Source notes for `docs/PLAN-nextstrain-alignment.md`. Read 2026-12-14 from the
pages cited under each claim. Everything here is what the docs and the live
repos actually say, with the gaps marked as gaps. Opinions and anything about
wildphylo belong in the plan, not here.

Three kinds of source are used, and they do not agree with each other:

1. The **template**, `nextstrain/pathogen-repo-guide`, which is the intended
   shape for a new repo.
2. The **CLI docs and release notes**, which define what the tooling requires.
3. The **live repos**, which are older than the template and show how much
   drift is tolerated in practice.

---

## 1. The template layout

`nextstrain/pathogen-repo-guide` is "a Nextstrain pathogen repository guide for
setting up a pathogen repo to hold the files necessary to run and maintain a
Nextstrain pathogen build". Its README also warns that the workflows "will
require customizations ... and should not be expected to 'just work'".
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/README.md>)

Top level (<https://github.com/nextstrain/pathogen-repo-guide>):

```
.github/workflows/      only pre-commit.yaml in the template
docs/nextstrain-internal/
ingest/
nextclade/
phylogenetic/
shared/
.gitattributes
.gitignore
.pre-commit-config.yaml
CHANGELOG.md
README.md
nextstrain-pathogen.yaml
```

### Inside a workflow directory

`ingest/` (<https://github.com/nextstrain/pathogen-repo-guide/tree/main/ingest>):

```
build-configs/nextstrain-automation/
defaults/            config.yaml, optionally nextclade_config.yaml
rules/               *.smk modules, included from Snakefile in run order
README.md
Snakefile
```

Per `ingest/README.md`: the workflow ingests public NCBI data and outputs
`results/metadata.tsv` and `results/sequences.fasta`; the Snakemake `workdir` is
hardcoded to the ingest directory; `build-configs/nextstrain-automation` holds
the config for "automated internal Nextstrain builds".
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/ingest/README.md>)

`phylogenetic/`
(<https://github.com/nextstrain/pathogen-repo-guide/tree/main/phylogenetic>):

```
build-configs/ci/     "CI build that runs with example data"
defaults/
example_data/
rules/                empty in the template
README.md
Snakefile
```

The template's phylogenetic rules are empty on purpose: "We do not have a
generalized phylogenetic workflow so the rules files are empty". Its default
output is `auspice/*.json`, and its stated input requirements are an ID column
matching the FASTA headers, dates in ISO 8601 (`YYYY-MM-DD`), and ambiguous
dates masked with `XX`.
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/phylogenetic/README.md>)

There is no `bin/` directory in either listing. Scripts in the live repos sit in
`scripts/`, either per workflow or at the top level.

### What is not in the template

No `ci.yaml`, no `ingest.yaml`, no `phylogenetic.yaml` under
`.github/workflows/`. The only workflow file there is `pre-commit.yaml`
(<https://github.com/nextstrain/pathogen-repo-guide/tree/main/.github/workflows>).
So `phylogenetic/build-configs/ci` exists in the template but nothing in the
template runs it. The example-data CI job is a convention of the live repos,
not something the template hands you.

---

## 2. `nextstrain-pathogen.yaml`

Two different jobs, from two sources.

**Marking the repo root.** Nextstrain CLI 8.2.0 added subdirectory support:
`nextstrain build` and `nextstrain shell` "now better support pathogen
repositories which place workflows in subdirectories", and "The top-level of the
repo must contain a `nextstrain-pathogen.yaml` file for this support to
activate." The file "may be empty for now". With it present the commands work
from the repo top level or from inside a workflow subdirectory, regardless of
runtime; the examples given are `nextstrain build mpox/ingest/`, `cd mpox` then
`nextstrain build ingest/`, and `cd phylogenetic` then `nextstrain build .`. For
containerized runtimes, the repo top level is mounted at `/nextstrain/build`.
(<https://github.com/nextstrain/cli/releases/tag/8.2.0>)

**Registration metadata.** The template's own copy carries a schema and a
workflow registry, and its header comments describe the contents as
"registration metadata" for `nextstrain setup` and `nextstrain run`, while the
file's existence is what "marks the top level of a Nextstrain pathogen repo"
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/nextstrain-pathogen.yaml>,
13 lines). Fields present there:

```yaml
$schema: https://nextstrain.org/schemas/pathogen/v0
workflows:
  ingest:
    compatibility:
      nextstrain run: true
```

Only `ingest` is registered in the template. The 8.2.0 release notes do not
mention `nextstrain run` or registration at all, and the notes also anticipate
future pathogen-level metadata "to aid indexing, listing, and attribution of
pathogen repos".

**Gap.** None of `commands/build/`, `commands/run/`, `commands/setup/` or the
community-builds guide mentions `nextstrain-pathogen.yaml`. The schema at
`https://nextstrain.org/schemas/pathogen/v0` has not been read, so the full
field set is unknown.

---

## 3. What the CLI requires

### `nextstrain build`

Usage is `nextstrain build [options] <directory> [...]`. It "Runs a pathogen
build in a Nextstrain runtime", and "The build directory should contain a
Snakefile, which will be run with snakemake". `<directory>` is documented only
as "Path to pathogen build directory". Runtime flags are `--docker` (marked
"(default)"), `--conda`, `--singularity`, `--ambient`, `--aws-batch`, plus
`--cpus`, `--memory`, `--env`, `--envdir`.
(<https://docs.nextstrain.org/projects/cli/en/stable/commands/build/>)

The docs do not say how the Snakefile is located when it is not at the top of
the given directory, what is mounted, or how the working directory is set. The
8.2.0 release notes (§2) are the source for the subdirectory and mount
behaviour.

### `nextstrain run`

Usage is
`nextstrain run [options] <pathogen-name>[@<version>]|<pathogen-path> <workflow-name> <analysis-directory> [<target> ...]`.
Notable points
(<https://docs.nextstrain.org/projects/cli/en/stable/commands/run/>):

- The pathogen must have been set up already: `<pathogen-name>[@<version>]` is
  "The name (and optionally, version) of a previously set up pathogen".
- A local path "must contain a separator (`/`) or consist entirely of the
  current directory (`.`) or parent directory (`..`) specifier".
- "Workflow names conventionally correspond directly to directory paths in the
  pathogen source, but this may not always be the case: the pathogen's
  registration info can provide an explicit path for a workflow name." Examples
  given are `phylogenetic/mpxv` and `phylogenetic/hmpxv1`.
- The analysis directory is the workflow's working directory "for all local
  inputs and outputs, including config files, input data files, resulting
  output data files, log files, etc." It is created if its parent exists.
- "Multiple versions of a pathogen may be set up and run independently without
  conflict."
- Against `build`: "Compared to `nextstrain build`, this command is a
  higher-level interface to running pathogen workflows that does not require
  knowledge of Git or management of pathogen repositories and source code. For
  now, the `nextstrain build` command remains more suitable for active
  authorship and development of workflows."

### `nextstrain setup`

`nextstrain setup [--dry-run] [--force] [--set-default] <pathogen-name>[@<version>[=<url>]]`,
or a runtime name instead. "For pathogens, set up involves downloading a
specific version of the pathogen's Nextstrain workflows. By convention, this
download is from Nextstrain's repositories." A version can be a tag, branch or
commit (`measles@v42`), and the fully specified form `<name>@<version>=<url>`
points at "a ZIP file containing the pathogen repository contents". Only the
Conda runtime supports fully automated setup.
(<https://docs.nextstrain.org/projects/cli/en/stable/commands/setup/>)

The practical consequence: `nextstrain run` of a repo that is not one of
Nextstrain's own needs either a local path or a `=<url>` pointing at a ZIP of
the repo contents, which a GitHub tag archive is.

---

## 4. Community builds: filenames are URLs

From <https://docs.nextstrain.org/en/latest/guides/share/community-builds.html>:

- URL scheme `nextstrain.org/community/<ORG>/<REPO>[/<NAME1>/<NAME2>/...]`, and
  "Note that dataset names are `/`-separated in the URL."
- "dataset files should be stored in a folder named `auspice`".
- "The filename must have the format `<REPO>[_<NAME1>[_<NAME2>[...]]].json`,
  where underscore-separated dataset-specific names (e.g. `<NAME1>`) are
  optional." The filename therefore starts with the repo name, and underscores
  become `/` in the URL. Worked examples on the page:
  `auspice/cov_229E_spike.json` serves at
  `nextstrain.org/community/emmahodcroft/cov/229E/spike`.
- Branch syntax `nextstrain.org/community/<ORG>/<REPO>@<BRANCH>[/<NAME1>/...]`.
  Files are assumed to be on the `master` branch by default: "if the default
  branch on your repo is `main` then you must specify this in the URL, e.g.
  `nextstrain.org/community/<ORG>/<REPO>@main`."
- Default dataset: if `auspice/<REPO>.json` exists, the bare repo URL loads it;
  otherwise the URL lists the available datasets.
- Narratives live in `narratives/` as `.md` files, served at
  `nextstrain.org/community/narratives/<ORG>/<REPO>[/<NAME1>/...]`.

The page states no character restrictions beyond that filename format, and says
nothing at all about repository structure, `nextstrain-pathogen.yaml`,
`shared/`, CI or changelogs.

The `@main` requirement is the trap worth repeating: a repo whose default branch
is `main` does not serve at its bare community URL without the `@main` suffix.

---

## 5. `shared/` and vendored code

`shared/` is "the directory that holds files that are shared across multiple
workflows", with the files it might hold given as `clades.tsv`, `exclude.txt`,
`lat_longs.tsv`, `mask.bed`, `reference.fasta`, and a warning: "Please be aware
of the multiple workflows that will be affected when editing files in this
directory!"
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/shared/README.md>)

Sync mechanism: "This repository uses `git subrepo` to manage copies of shared
scripts in `vendored`, from `nextstrain/shared`." Not a submodule and not a
subtree. The update instructions live in `shared/vendored/README.md`, which has
not been read.

---

## 6. The live repos drift from the template

Fetched 2026-12-14. Top-level entries verbatim.

**`nextstrain/ebola`** (default branch `main`, the closest match to the
template) (<https://github.com/nextstrain/ebola>):

```
.github  ingest  nextclade  phylogenetic  shared
.gitattributes  .gitignore  .pre-commit-config.yaml
CHANGELOG.md  README.md  nextstrain-pathogen.yaml  pyproject.toml
```

`phylogenetic/` holds `build-configs/`, `defaults/`, `example_data/bdbv/`,
`rules/`, `scripts/`, `workflows/bdbv-2026-epi/`, `README.md`, `Snakefile`
(<https://github.com/nextstrain/ebola/tree/main/phylogenetic>). Note
`example_data/bdbv/`, not a bare `example_data/`: the example set is per build.

`phylogenetic/rules/`: `adar.smk`, `annotate_phylogeny.smk`, `config.smk`,
`construct_phylogeny.smk`, `export.smk`, `multiple_inputs.smk`,
`nextclade.smk`, `subsample.smk`. `ingest/rules/`: `curate.smk`, `fetch.smk`.
`phylogenetic/build-configs/`: `chores/`, `ci/`, `nextstrain-automation/`.

`phylogenetic/defaults/` is the interesting one, because it shows the file
naming convention for a repo with several builds: `auspice-config_ebov_all-outbreaks.json`,
`auspice-config_ebov_west-africa-2014.json`, `auspice-config_bdbv_drc-uganda-2026.json`,
`colors-ebov-west-africa-2014.txt`, `config.yaml`, `config-local-inputs.yaml`,
`description_ebov_all-outbreaks.md`, `exclude_bdbv.txt`, `exclude_patents.txt`,
`include_ebov_west-africa-2014.txt`, `lat_longs.tsv`,
`outgroup_bdbv_drc-uganda-2026.fasta`, `warning_ebov_all-outbreaks.md`
(<https://github.com/nextstrain/ebola/tree/main/phylogenetic/defaults>).
So: `<kind>_<virus>_<build>.<ext>`, one auspice config and one description per
build, as `docs/NEXTSTRAIN.md` §5 already argues for.

`.github/workflows/`: `ci.yaml`, `ingest.yaml`, `phylogenetic.yaml`,
`pre-commit.yaml`.

**`nextstrain/avian-flu`** (default branch `master`, 19 top-level entries)
(<https://github.com/nextstrain/avian-flu>):

```
.github  build-configs/ci  clade-labeling  config  example_data/gisaid
genome-focused  ingest  quickstart-build  rules  scripts  segment-focused
shared/vendored
.gitattributes  .gitignore  CHANGELOG.md  README.md  Snakefile.clades
batch.py  nextstrain-pathogen.yaml
```

No `phylogenetic/` and no top-level `Snakefile`. The two analyses are
`segment-focused/` and `genome-focused/`, each with its own `Snakefile` and
`config.yaml`, over shared top-level `rules/`. `.github/workflows/`: `ci.yaml`,
`genoflu-gisaid.yaml`, `ingest-ncbi.yaml`,
`ingest-to-phylogenetic-ncbi.yaml`, `phylogenetic-gisaid.yaml`,
`phylogenetic-ncbi.yaml`.

**`nextstrain/rsv`** (default branch `master`)
(<https://github.com/nextstrain/rsv>):

```
.github  config  dms-data  example_data  ingest  nextclade  profiles/default
scripts  shared/vendored  workflow
.gitattributes  .gitignore  CHANGELOG.md  README.md  Snakefile
config.schema.yaml  nextstrain-pathogen.yaml
```

Root `Snakefile`, rules under `workflow/snakemake_rules/`, and a
`config.schema.yaml`. `.github/workflows/`: `ci.yaml`,
`fetch-and-ingest.yaml`, `rebuild.yaml`.

What all three share, and nothing else: `.github/`, `ingest/`,
`shared/`, `CHANGELOG.md`, `README.md`, `nextstrain-pathogen.yaml`,
`.gitattributes`, `.gitignore`, and a `ci.yaml` workflow. The
`ingest`/`phylogenetic`/`nextclade` triple is only fully present in ebola.
`avian-flu` and `rsv` predate the template and keep `master`.

---

## 7. CHANGELOG conventions

Both the template and ebola open with the same framing: the changelog documents
breaking changes, new features, bug fixes, and config value changes affecting
the usage and the outputs of the workflows, and both point at the ncov change
log as the formatting example
(<https://github.com/nextstrain/pathogen-repo-guide/blob/main/CHANGELOG.md>,
<https://github.com/nextstrain/ebola/blob/main/CHANGELOG.md>,
<https://github.com/nextstrain/ncov/blob/HEAD/docs/src/reference/change_log.md>).

The template's file has no entries. Ebola's has an `H2` year heading (`2026`)
and newest-first bullets of the form `DD Month YYYY: <component> - <text>` or
`DD Month YYYY: <text>`, with a zero-padded day, full month name and four-digit
year. Verbatim entries:

- "13 October 2026: phylogenetic - support use of cached remote inputs. See
  nextstrain/shared#87 for more details."
- "30 September 2026: Both BDBV builds now keep ambiguous nucleotides & Ns
  rather than inferring them."
- "03 September 2026: The config param `strain_id_field` has been replaced by
  input-specific `id_field` params."

The third continues with how to restore the previous behaviour and a minimum
Augur version, which is the pattern worth copying: a config-value change says
what to set to get the old result back.

## 8. Releases: pathogen repos do not tag

`nextstrain/ebola` has no tags and no releases
(<https://github.com/nextstrain/ebola/tags> shows "There aren't any releases
here"). `avian-flu` and `rsv` show an empty Releases section on their root
pages, though their tags pages were not checked. The dated changelog is the
version record for a build repo.

Tools are the opposite case: `auspice`, `nextclade`, `evofr` and `Freyja` tag
and publish releases. That split (builds get a changelog, tools get releases)
is the one in the git-habits survey, and it is consistent with what is above.

---

## 9. The pre-commit set

Full contents of
<https://github.com/nextstrain/pathogen-repo-guide/blob/main/.pre-commit-config.yaml>
as read on 2026-12-14. Revisions are the template's and are already old; pin
current ones rather than copying these.

```yaml
default_language_version:
  python: python3
exclude: '\.(tsv|fasta|gb)$|^shared/vendored/'
repos:
  - repo: https://github.com/pre-commit/sync-pre-commit-deps
    rev: v0.0.1
    hooks:
      - id: sync-pre-commit-deps
  - repo: https://github.com/shellcheck-py/shellcheck-py
    rev: v0.10.0.1
    hooks:
      - id: shellcheck
  - repo: https://github.com/rhysd/actionlint
    rev: v1.6.27
    hooks:
      - id: actionlint
        entry: env SHELLCHECK_OPTS='--exclude=SC2027' actionlint
  - repo: https://github.com/pre-commit/pre-commit-hooks
    rev: v4.6.0
    hooks:
      - id: trailing-whitespace
      - id: check-ast
      - id: check-case-conflict
      - id: check-docstring-first
      - id: check-json
      - id: check-executables-have-shebangs
      - id: check-merge-conflict
      - id: check-shebang-scripts-are-executable
      - id: check-symlinks
      - id: check-toml
      - id: check-yaml
      - id: destroyed-symlinks
      - id: detect-private-key
      - id: end-of-file-fixer
      - id: fix-byte-order-marker
  - repo: https://github.com/astral-sh/ruff-pre-commit
    rev: v0.4.6
    hooks:
      - id: ruff
```

Two things to notice. The `exclude` pattern keeps hooks off data files and off
vendored code, which matters because `end-of-file-fixer` on a FASTA is a
silent data edit. And `ruff` is in the set, so wildphylo's existing ruff
configuration is the hook's configuration; there is nothing to reconcile.

---

## 10. What has not been checked

- The `nextstrain.org/schemas/pathogen/v0` schema, so the full field set of
  `nextstrain-pathogen.yaml` is unknown.
- `shared/vendored/README.md` and the `git subrepo` update procedure.
- `nextclade/` in the template.
- The contents of the template's and avian-flu's and rsv's Snakefiles.
- `avian-flu/segment-focused/` and `genome-focused/` beyond what the README
  says, and `rsv/workflow/snakemake_rules/`.
- Whether `nextstrain.org` indexes community repos using
  `nextstrain-pathogen.yaml` today.
