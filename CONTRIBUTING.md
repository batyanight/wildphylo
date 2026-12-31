# Contributing

## Setup

```bash
git clone https://github.com/batyanight/wildphylo.git
cd wildphylo
conda env create -f environment.yml      # loose floors; or, for the exact pins:
                                         #   conda-lock install -n wildphylo conda-lock.yml
conda activate wildphylo
pip install -e ".[dev]"                  # installs the `wildphylo` command from src/
wildphylo --help                         # every stage and step
pytest -m 'not slow and not needs_tools' # the fast suite; plain `pytest` runs everything
```

`conda-lock.yml` carries the exact versions; `environment.yml` is the human
spec. After changing `environment.yml`, regenerate the lock and commit both:

```bash
conda-lock -f environment.yml -p osx-arm64 -p linux-64 --lockfile conda-lock.yml
```

## Layout

Code lives in `src/wildphylo/`. `cli.py` is the `wildphylo` command and
`stages/<stage>.py` holds that stage's steps; the other modules are shared
library code (`newick.py`, `temporal.py`, `beastlog.py`, ...). The full map is in
the README's repository layout. Use the terms in `GLOSSARY.md` for names, config
keys and commit messages; if a concept is missing, add it there first.

To add a step, write `run(args) -> int` in the stage module, decorate it with
`@step("<stage>", "<name>", "one-line help")` and give the module an
`add_arguments_<name>` hook. The run function's docstring is the step's
`wildphylo <stage> <name> --help` text, so put the rationale there: why the step
exists, what it checks, how to read its output. The exit code is the verdict.

## Adding a pathogen

```bash
cp config/pathogen/_template.yaml config/pathogen/myvirus.yaml
$EDITOR config/pathogen/myvirus.yaml
wildphylo config validate config/pathogen/myvirus.yaml
snakemake -s src/wildphylo/workflow/Snakefile --configfile config/pathogen/myvirus.yaml -n
```

The dry run validates the config before anything downloads. Work through its
warnings first. The template deliberately fails validation until you replace
the placeholder taxid.

Open a New Pathogen issue and work the checklist.

Once the pathogen has an analysis, its config belongs in that pathogen's own
repository, not here (DR-011). `config/pathogen/` keeps only `_template.yaml`,
`cdv-smoke.yaml` (the pipeline's own smoke fixture) and configs for pathogens
that have no repository yet. Configs the tests need as realistic fixtures go in
`tests/fixtures/configs/`.

## Pre-commit hooks

`.pre-commit-config.yaml` holds the commit-time checks, modelled on the
Nextstrain pathogen repositories: shellcheck, actionlint, YAML, JSON and TOML
syntax, merge-conflict markers and ruff. Data files (`.tsv`, `.fasta`, `.gb`)
and `builds/` are excluded. After cloning, install the hooks once:

```bash
pip install pre-commit
pre-commit install
pre-commit run --all-files    # optional: check the whole tree now
```

CI runs `pre-commit run --all-files` as its own job, so a hook failure blocks
the merge. Update the pinned revs with `pre-commit autoupdate`, but keep the
ruff hook inside the range in `pyproject.toml` so the hook and CI agree.

## Testing and linting

Every behavioural change needs a test. Steps are tested in-process through
`cli.main([...])` on the small fixtures in `tests/fixtures/`, so the suite
finishes in seconds. Run lint and types after each change, not at the end; CI
runs the same three commands and a failure blocks the merge:

```bash
ruff check src/ tests/
ruff format --check src/ tests/
mypy
```

`ruff` and `mypy` come with the environment and the `dev` extra. The rule set is
pinned in `pyproject.toml` (`select = ["ALL"]` with a justified ignore list),
and mypy runs strict on `src/`.

Two rules specific to this project:

**A check that never fires provides no assurance.** If you add a validation
check, add a test that makes it fire, not only one that passes.

**A failing test on a synthetic fixture sometimes means the fixture is
unrealistic.** The segment congruence tests were first written on six-taxon
trees, which have only three informative splits, so a full clade swap topped
out at RF 0.33, below the 0.40 threshold. The tempting fix was lowering the
threshold, which would have been wrong for real data. Check the fixture before
you change a constant.

## Changelog

A change that alters how a build is run or what it outputs adds an entry to
`CHANGELOG.md` under `## Unreleased`, in the same pull request: config keys
added, renamed or removed, changed defaults and thresholds, new or removed
outputs, and changes to the command line. An internal refactor with no visible
effect needs no entry. The reasoning behind a changed number still goes in
`docs/DECISIONS.md`; the changelog entry says what changed and points there.

## Releases

wildphylo is a tool that pathogen repositories pin by version, so every tag
gets a published GitHub release with its changelog section as the notes. A
release is one pull request and three commands:

1. In a pull request, write the new version in `pyproject.toml`,
   `src/wildphylo/__init__.py` and `CITATION.cff` (with `date-released`). A
   test fails if the three disagree. In `CHANGELOG.md`, rename `## Unreleased`
   to `## vX.Y.Z (YYYY-MM-DD)` and add an empty `## Unreleased` above it.
2. After the merge, tag the merge commit and push the tag:

   ```bash
   git tag -a vX.Y.Z -m "wildphylo X.Y.Z"
   git push origin vX.Y.Z
   ```

3. Publish the release with that version's changelog section as its notes:

   ```bash
   awk '/^## vX\.Y\.Z /{f=1;next} /^## /{f=0} f' CHANGELOG.md > notes.md
   gh release create vX.Y.Z --verify-tag --title vX.Y.Z --notes-file notes.md
   ```

`gh release list` should then show one release per tag. Uploading the package
to PyPI is a separate step done by hand; no workflow does it.

## Scientific changes

Anything that changes a number (a threshold, a default policy, a prior) needs
an entry in `docs/DECISIONS.md` recording the decision, the justification, the
alternative's cost, and the pitfalls of the choice made. "It's the standard
approach" is not a justification; say why it is right *here*.
