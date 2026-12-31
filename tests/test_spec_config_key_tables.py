"""The key tables of ``docs/SPEC-config.md`` against ``config/pathogen/_template.yaml``.

The spec describes keys row by row. A pull request that removes a key from the
template but leaves its row describing it as live makes the spec untrue
(#60 and #62 each needed a review round for this). The rule: every key named in
the first column of a table whose header starts with "Key" is in the template,
or is read by code under ``src/wildphylo/``, or its row says "Removed". The
middle clause is there because the template leaves out keys the code reads
(``hosts.dta_states``, ``nextstrain.update.min_new_accessions`` and others,
listed in the spec's "Defect list B"); a key that is neither documented nor
read, and not marked Removed, is a row describing something that no longer exists.

How the tables name keys, which the reader below has to handle:

- a dotted path from the top level (``fetch.taxid``), or a bare name relative to
  the section heading (``min_r_squared`` under ``### temporal_signal``) or to
  the key named in the paragraph above the table (``enabled`` under
  ``beast.discrete_trait``);
- several keys in one cell (``hosts.min_group_size``, ``hosts.dta_other``), and
  a bare name after a dotted one, which is a child when the dotted one is a
  section (``beast.date_randomisation`` and its ``replicates``) and a sibling
  when it is a key (``nextstrain.update.min_new_accessions``, ``max_new_accessions``);
- words in parentheses after a key, which are commentary, not keys.
"""

from __future__ import annotations

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
SPEC = ROOT / "docs" / "SPEC-config.md"
TEMPLATE = ROOT / "config" / "pathogen" / "_template.yaml"

# The `###` heading of a section of the spec, and the config key it describes.
HEADING_PREFIX = {
    "Top level": "",
    "fetch": "fetch",
    "locus and loci": "locus",
    "dates": "dates",
    "segments": "segments",
    "hosts": "hosts",
    "exclude": "exclude",
    "references": "references",
    "alignment": "alignment",
    "tree": "tree",
    "temporal_signal": "temporal_signal",
    "beast": "beast",
    "subsample": "subsample",
    "nextstrain": "nextstrain",
}
TOP_LEVEL = {p for p in HEADING_PREFIX.values() if p} | {"loci", "virus", "id", "name"}


def _live_paths(template_text: str) -> set[str]:
    """Every dotted path of the template's uncommented YAML, sections included."""
    found: set[str] = set()

    def walk(node: object, prefix: str) -> None:
        if isinstance(node, dict):
            for k, v in node.items():
                path = f"{prefix}.{k}" if prefix else str(k)
                found.add(path)
                walk(v, path)

    walk(yaml.safe_load(template_text), "")
    return found


def _commented_leaves(template_text: str) -> set[str]:
    """Keys the template documents inside comments (an optional key left commented out)."""
    return set(re.findall(r"^\s*#+\s*([A-Za-z_][A-Za-z0-9_]*):", template_text, re.MULTILINE))


def _first_cell_keys(cell: str, prefix: str, live: set[str]) -> list[str]:
    """The key paths named in one first-column cell."""
    cell = re.sub(r"\([^)]*\)", "", cell)  # commentary in parentheses
    keys: list[str] = []
    top = TOP_LEVEL | {p.split(".")[0] for p in live}
    previous: str | None = None
    for raw in re.findall(r"`([^`]+)`", cell):
        token = raw.strip()
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*", token):
            continue
        if ("." in token and token.split(".")[0] in top) or (
            token in top and previous is None and not prefix
        ):
            path = token
        elif previous is not None and "." not in token:
            # a bare name after a dotted one: child of a section, sibling of a key
            is_section = any(p.startswith(previous + ".") for p in live)
            parent = (
                previous if (is_section or previous == "loci") else previous.rpartition(".")[0]
            )
            path = f"{parent}.{token}" if parent else token
        else:
            path = f"{prefix}.{token}" if prefix else token
        keys.append(path)
        previous = path
    return keys


def key_rows(spec_text: str, template_text: str):
    """Yield (line number, key path, row text) for every key in every key table."""
    live = _live_paths(template_text)
    prefix = ""
    section_prefix = ""
    in_key_table = False
    for number, line in enumerate(spec_text.splitlines(), 1):
        heading = re.match(r"###? (.+)", line)
        if heading:
            section_prefix = prefix = HEADING_PREFIX.get(heading.group(1).strip(), "")
            in_key_table = False
            continue
        # A paragraph that opens with a section's name sets the prefix of the table below.
        para = re.match(r"`(beast\.[a-z_]+)`[.:]", line)
        if para:
            prefix = para.group(1)
        if not line.startswith("|"):
            in_key_table = False
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells[0] == "Key":
            in_key_table = True
            continue
        if not in_key_table or set(cells[0]) <= {"-", " "}:
            continue
        for path in _first_cell_keys(cells[0], prefix or section_prefix, live):
            yield number, path, line


def _names_read_in_src() -> set[str]:
    """Every quoted identifier in the package: the keys the code (or the Snakefile) looks up."""
    names: set[str] = set()
    for path in (ROOT / "src" / "wildphylo").rglob("*"):
        if path.suffix == ".py" or path.name == "Snakefile":
            names |= set(re.findall(r"[\"']([A-Za-z_][A-Za-z0-9_]*)[\"']", path.read_text()))
    return names


def failures(
    spec_text: str, template_text: str, read_in_src: frozenset[str] | set[str] = frozenset()
) -> list[tuple[int, str]]:
    """Rows whose key is in none of: the template, the code, a row marked Removed."""
    live = _live_paths(template_text)
    commented = _commented_leaves(template_text)
    out = []
    for number, path, row in key_rows(spec_text, template_text):
        leaf = path.rpartition(".")[2]
        if path in live or leaf in commented or leaf in read_in_src or "Removed" in row:
            continue
        out.append((number, path))
    return out


def test_every_key_in_a_key_table_is_in_the_template_or_read_by_code_or_removed():
    bad = failures(SPEC.read_text(), TEMPLATE.read_text(), _names_read_in_src())
    assert not bad, "\n".join(f"docs/SPEC-config.md:{n}: {key}" for n, key in bad)


def test_the_reader_finds_the_tables():
    """A reader that silently finds nothing would pass the test above for any spec."""
    rows = list(key_rows(SPEC.read_text(), TEMPLATE.read_text()))
    assert len(rows) > 100, len(rows)
    assert any(path == "beast.discrete_trait.enabled" for _, path, _ in rows)
    assert any(path == "temporal_signal.min_r_squared" for _, path, _ in rows)


TINY_TEMPLATE = "a:\n  b: 1\n  # c: 2\n"


def test_a_removed_key_without_the_word_removed_fails():
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.gone` | string |\n"
    assert failures(spec, TINY_TEMPLATE) == [(5, "a.gone")]
    marked = spec.replace("string", "**Removed 2026-12-15**")
    assert failures(marked, TINY_TEMPLATE) == []


def test_a_cell_with_several_keys_is_checked_key_by_key():
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.b`, `a.c` (note) | x |\n"
    assert failures(spec, TINY_TEMPLATE) == []
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.b`, `a.d` | x |\n"
    assert failures(spec, TINY_TEMPLATE) == [(5, "a.d")]
