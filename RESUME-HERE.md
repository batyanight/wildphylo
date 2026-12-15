# Resume here

Where the work stands, for a session picking wildphylo up cold. The nightly
ticket run reads this file as part of the project's list of work.

Last updated: 2026-12-14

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
  branch that is up to date; a direct push is refused.
- Anything that changes a number (a threshold, a default, a prior) needs a DR
  entry in `docs/DECISIONS.md`.
- A check that never fires provides no assurance: add a test that makes it
  fail, not only one that passes.
- Prose in `docs/` is checked (`scripts/check-prose.sh`). A spec states what is
  true; it does not narrate who checked it.

## Current state

**Released.** 0.3.1 is on PyPI (`pip install wildphylo`), tagged, with a GitHub
release. `~/.pypirc` holds a project-scoped token. `main` is green and no pull
requests are open.

**Not finished.**

- A 0.0.0 placeholder is still live on PyPI and should be yanked. It needs the
  PyPI web UI and a password, so only Batya can do it:
  https://pypi.org/manage/project/wildphylo/releases/
- `docs/SPEC-pipeline.md` and `docs/SPEC-config.md` were merged without anyone
  but their author reading them. An adversarial pass corrected 40 statements
  the code contradicted. Claims still marked unverified in the text are
  genuinely unverified, mostly things needing a real Snakemake run.
- `docs/DECISIONS.md` and `docs/SPEC-eeev.md` are exempt from the prose check's
  em-dash rule (82 instances). A test pins that list; it should only shrink.

**Next, in order.**

1. The gate-integrity bugs: #12 first. The comparison gate never fires, because
   it reads `r_squared` and `slope` at the top level of the temporal report
   where the real file nests them under `regressions[0]`. Then #11 (an explicit
   `on_fail: null` lets a failing locus through) and #13 (DRT replicates ignore
   the date policy).
2. #14: delete the config keys nothing reads (`substitution_model`,
   `subsample.strata`, `temporal_signal.on_weak`), and make `config validate`
   warn on an unknown key so the next dead key is caught when it is added.
3. #5 and #8 together, then release 0.3.2. Both change the PyPI page, which
   only updates on a release.
4. EEEV (#2): the Q2 metadata probe, then the Q1 extension. `docs/SPEC-eeev.md`
   is the spec; do not start Q1 before the probe has run.

**Nothing is blocked on a decision.** The Nextstrain alignment plan
(`docs/PLAN-nextstrain-alignment.md`) is settled: pathogen repos adopt the
layout first, wildphylo's own workflow split is last and blocks nothing.

## Suggested skills

`to-spec` before #11, #12 or #13, since each needs a DR entry.
`review-before-commit` on any code change touching a gate.
