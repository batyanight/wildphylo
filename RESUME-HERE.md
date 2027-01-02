# Resume here

Where the work stands, for a session picking wildphylo up cold. The nightly
ticket run reads this file as part of the project's list of work.

Last updated: 2027-01-01, 10:38 PM

## How to start

```bash
cd ~/projects/wildphylo
conda activate wildphylo
pip install -e ".[dev]"
wildphylo config doctor        # is this env's install sound? run this first
pytest -m 'not slow and not needs_tools'
```

`wildphylo config doctor` exists because a stale editable install breaks
`pytest`, the CLI and every Snakemake dry run at once, with three errors that
look like different problems. Run it before debugging anything confusing.

Orientation, in order: `CLAUDE.md`, then `docs/SPEC-pipeline.md` for what the
tool guarantees, `docs/SPEC-config.md` for the config contract,
`docs/DECISIONS.md` for why anything is the way it is.

## Standing rules

- Every change goes through a pull request. `main` requires six checks and a
  branch that is up to date.
- Anything that changes a number (a threshold, a default, a prior) needs a DR
  entry in `docs/DECISIONS.md`.
- A check that never fires provides no assurance: add a test that makes it
  fail, not only one that passes.
- Prose in `docs/` is checked (`scripts/check-prose.sh`). A spec states what is
  true; it does not narrate who checked it.

## Current state

Done when: every box on #2 is ticked, the dry run included.

EEEV comes first and the release later (batyanight/home#591, decided
2026-12-31).

**Released.** 0.3.1 is on PyPI (`pip install wildphylo`), tagged, with a GitHub
release. `~/.pypirc` holds a project-scoped token. `main` is green and no pull
requests are open.

**Merged since 0.3.1, not released.** Everything under `## Unreleased` in
`CHANGELOG.md`, with DR-016 to DR-024 behind it. The tickets the last version
of this file listed as next are closed: #5, #8, #11, #12, #13, #14 and #15.
Some of the changes can make a config that validated on 0.3.1 fail or read
differently. Three examples: `imprecise_date_policy: exclude` is refused
(DR-022), two length defaults are 300 (DR-023), and a segment pair with no
split left to compare reads `unknown` (DR-024). The changelog's "Config" and
"Behaviour" sections list the rest.

**Not finished.**

- A 0.0.0 placeholder is still live on PyPI and should be yanked. It needs the
  PyPI web UI and a password, so only Batya can do it (batyanight/home#590):
  https://pypi.org/manage/project/wildphylo/releases/
- A misspelt key inside a section passes `config validate` without a message.
  Only top-level keys are checked. #61 holds it and needs a spec first.
- `docs/SPEC-config.md` and `docs/SPEC-pipeline.md` state what each key and
  gate does, so a change that removes a key or a gate leaves sentences behind
  that are no longer true. Correct them in the same pull request. Since #64 the
  two specs cite Python code by name (the prose check refuses a `file.py:N`
  citation in them), and `tests/test_spec_config_key_tables.py` checks the key
  tables of `docs/SPEC-config.md`. The `Snakefile` citations in
  `docs/SPEC-config.md` name the rule (#68).
- `docs/DECISIONS.md` and `docs/SPEC-eeev.md` are exempt from the prose check's
  em-dash rule. A test pins that list; it should only shrink.

**Next, in order.**

1. EEEV (#2). The metadata probe and the host coverage report are done. What
   is left is the unticked boxes on #2, in the order of `docs/SPEC-eeev.md`
   section 10: the hand-check of locus names, the config and the host table,
   then the dry run. The Q1 extension comes after.
2. #61: write the spec, then the check for unknown nested keys.
3. A release, after EEEV. The PyPI page is the README and only updates on a
   release, and #8 changed the README. `CONTRIBUTING.md`, "Releases", has the
   steps; the upload to PyPI is by hand. Until then an EEEV repo pins a
   commit, not a version.

**Blocked on a decision:** nothing. The Nextstrain alignment plan
(`docs/PLAN-nextstrain-alignment.md`) is proposed and nothing of it is
implemented. Its order is settled: pathogen repos adopt the layout first,
wildphylo's own workflow split is last and blocks nothing.

## Suggested skills

`to-spec` before #61, and before anything that needs a DR entry.
`review-before-commit` on any code change touching a gate.
