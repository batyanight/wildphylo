"""Tests for ``scripts/check-prose.sh``.

The check exists because the specs in #10 were drafted by subagents and
arrived narrating their own process inside documents meant to describe the
pipeline. About twenty instances were removed by hand, and the check found one
more that the manual pass had missed, which is the argument for having it.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "check-prose.sh"

# Each is (name, line that must be flagged). A check that never fires provides
# no assurance, so every pattern the script claims to catch is exercised.
VIOLATIONS = [
    ("first person", "I did not reopen those lines, so this is unverified."),
    ("process reference", "The exit code is reported by the verifier, not reproduced."),
    ("transient state", "The fix is already in the working tree, uncommitted."),
    ("prose em dash", "The gate runs first — then the chain is scheduled."),
    ("curly quote", "The verdict is “pass” for this locus."),
    ("stock phrase", "It is worth noting that the clock prior is measured."),
]


@pytest.fixture
def repo(tmp_path):
    """A throwaway git repo with one tracked Markdown file."""
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    shutil.copytree(ROOT / "scripts", tmp_path / "scripts")
    (tmp_path / "docs").mkdir()
    return tmp_path


def write_and_check(
    repo: Path, text: str, name: str = "thing.md"
) -> subprocess.CompletedProcess[str]:
    doc = repo / "docs" / name
    doc.write_text(text + "\n")
    subprocess.run(["git", "add", "-f", f"docs/{name}"], cwd=repo, check=True)
    return subprocess.run(
        ["bash", str(repo / "scripts" / "check-prose.sh"), str(repo)],
        capture_output=True,
        text=True,
        check=False,
    )


def test_the_repo_is_clean():
    r = subprocess.run(["bash", str(SCRIPT)], capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stdout


@pytest.mark.parametrize(("name", "line"), VIOLATIONS, ids=[v[0] for v in VIOLATIONS])
def test_each_pattern_is_caught(repo, name, line):
    r = write_and_check(repo, line)
    assert r.returncode == 1, f"{name} was not caught: {line!r}"


def test_clean_prose_passes(repo):
    r = write_and_check(repo, "The temporal gate refuses to schedule the Bayesian branch.")
    assert r.returncode == 0, r.stdout


def test_a_fenced_code_block_is_not_prose(repo):
    """A code sample naming a flagged pattern is not a violation."""
    r = write_and_check(repo, '```\nprint("I did not reopen those lines")\n```')
    assert r.returncode == 0, r.stdout


def test_the_glossary_separator_and_headings_are_not_flagged(repo):
    r = write_and_check(repo, "## DR-001 — Title\n\n- **term** — its definition.")
    assert r.returncode == 0, r.stdout


LINE_CITATION = "The comparison is made at `temporal.py:239`."


@pytest.mark.parametrize("spec", ["SPEC-config.md", "SPEC-pipeline.md"])
def test_a_line_number_citation_in_a_spec_is_refused(repo, spec):
    r = write_and_check(repo, LINE_CITATION, name=spec)
    assert r.returncode == 1, r.stdout
    assert f"docs/{spec}:1:" in r.stdout
    assert "cite the function or constant by name" in r.stdout


def test_a_line_number_citation_in_another_doc_passes(repo):
    """Decision records and other docs keep their line citations."""
    r = write_and_check(repo, LINE_CITATION, name="DECISIONS-note.md")
    assert r.returncode == 0, r.stdout


def test_a_citation_by_name_in_a_spec_passes(repo):
    r = write_and_check(
        repo, "The comparison is made in `temporal.py`, `_gate()`.", name="SPEC-config.md"
    )
    assert r.returncode == 0, r.stdout


def test_the_grandfather_list_does_not_grow():
    """
    The em-dash exemption covers two files written before the check existed.
    It is debt, so it is pinned here: adding a file to it has to be a
    deliberate edit to this test, not something that happens quietly.
    """
    text = SCRIPT.read_text()
    line = next(ln for ln in text.splitlines() if ln.startswith("grandfathered="))
    assert line == "grandfathered='^(docs/DECISIONS\\.md|docs/SPEC-eeev\\.md)$'", line
