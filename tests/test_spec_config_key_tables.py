"""The key tables of ``docs/SPEC-config.md`` against ``config/pathogen/_template.yaml``.

The spec describes keys row by row. A pull request that removes a key from the
template but leaves its row describing it as live makes the spec untrue
(#60 and #62 each needed a review round for this). The rule: every key named in
the first column of a table whose header starts with "Key" is

- in the template (a commented example line counts), or
- in ``READ_BY_CODE``, the keys code under ``src/wildphylo/`` reads and the template
  leaves out (the spec's "Defect list B"), or in ``DOCUMENTED_NOT_READ``, keys the
  spec itself documents as not read, or
- on a row marked Removed: a cell after the first starts with "Removed".

A key that is none of these is a row describing something that no longer exists.
Both sets hold full dotted paths, so ``fetch.chain_length`` is not known because
``beast.chain_length`` is.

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


def _template_paths(template_text: str) -> set[str]:
    """Every dotted path the template shows: live YAML, and keys in commented example lines.

    A commented key is placed by its indentation under the nearest key above it
    with less indentation, as in ``# segments:`` then ``#   congruence_gate: true``.
    """
    found = _live_paths(template_text)
    stack: list[tuple[int, str]] = []  # (indent, path)
    for line in template_text.splitlines():
        live = re.match(r"^( *)([A-Za-z_]\w*):(?:\s|$)", line)
        comment = re.match(r"^( *)#( *)([a-z_]\w*):(?:\s|$)", line)
        if live:
            indent, key, commented = len(live.group(1)), live.group(2), False
        elif comment:
            indent = len(comment.group(1)) + max(len(comment.group(2)) - 1, 0)
            key, commented = comment.group(3), True
        else:
            continue
        while stack and stack[-1][0] >= indent:
            stack.pop()
        path = f"{stack[-1][1]}.{key}" if stack else key
        stack.append((indent, path))
        if commented:
            found.add(path)
    return found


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


# Keys the code reads that the template does not show, by full dotted path. Each
# was checked against the code (a `.get("key")` on that section's mapping) when it
# was added. `loci.*` are the keys of one entry of the `loci` list.
READ_BY_CODE = frozenset(
    {
        "accept_unreviewed",  # config.py KNOWN_TOP_LEVEL, Snakefile
        "build_date",  # Snakefile, stages/publish.py
        "virus",
        "virus.segmented",  # config.py validate(), Snakefile
        "virus.expected_rate_range",  # preflight.py check_clock_prior()
        "loci",
        "loci.aliases",
        "loci.analyse",
        "loci.segment",
        "loci.clock_rate_prior",
        "loci.clock_rate_source",
        "loci.imprecise_date_policy",
        "locus.segment",  # a single locus block is read the same way (curate.loci_of)
        "locus.clock_rate_prior",
        "locus.clock_rate_source",
        "locus.imprecise_date_policy",
        "hosts.dta_states",
        "hosts.dta_other",
        "hosts.vector_policy",  # config.py validate() only
        "tree.binary",  # Snakefile
        "tree.extra_args",  # Snakefile
        "beast.discrete_trait.poisson_lambda",  # stages/beast.py
        "nextstrain.description",
        "nextstrain.color_by",  # alias of colour_by
        "nextstrain.build_url",
        "nextstrain.update.min_new_accessions",
        "nextstrain.update.max_new_accessions",
    }
)

# Keys the spec documents as not read by the code (validated or described only).
# They are in no template line, so the spec's own "not read" wording is the evidence.
DOCUMENTED_NOT_READ = frozenset(
    {
        "beast.date_randomisation.chain_length",  # config.py validates it; no step uses it
        "locus.analyse",  # read on `loci` entries only; a single `locus` ignores it
    }
)


def failures(
    spec_text: str, template_text: str, known: frozenset[str] | set[str] = frozenset()
) -> list[tuple[int, str]]:
    """Rows whose key is in none of: the template, `known`, or marked Removed.

    A row is marked Removed when a cell after the first starts with "Removed"
    (bold markers ignored), not when the word appears somewhere in the row.
    """
    template = _template_paths(template_text)
    out = []
    for number, path, row in key_rows(spec_text, template_text):
        cells = [c.strip().lstrip("*").strip() for c in row.strip().strip("|").split("|")[1:]]
        if path in template or path in known or any(c.startswith("Removed") for c in cells):
            continue
        out.append((number, path))
    return out


def test_every_key_in_a_key_table_is_in_the_template_or_read_by_code_or_removed():
    bad = failures(SPEC.read_text(), TEMPLATE.read_text(), READ_BY_CODE | DOCUMENTED_NOT_READ)
    assert not bad, "\n".join(
        f"docs/SPEC-config.md:{n}: `{key}` is in no template line (a commented example "
        "counts), not in READ_BY_CODE or DOCUMENTED_NOT_READ in this test file, and its "
        'row has no cell starting "Removed". Add the key to one of the two sets '
        "(after checking the code), or fix the row."
        for n, key in bad
    )


def test_the_two_sets_hold_only_keys_the_template_lacks():
    """A key that gains a template line leaves the sets, so they stay a list of gaps."""
    template = _template_paths(TEMPLATE.read_text())
    both = READ_BY_CODE | DOCUMENTED_NOT_READ
    assert not both & template, sorted(both & template)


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


def test_a_key_is_known_by_its_full_path_not_its_last_name():
    """`fetch.chain_length` is not a key because `beast.chain_length` is."""
    spec = "### fetch\n\n| Key | Type |\n|---|---|\n| `fetch.chain_length` | int |\n"
    assert failures(spec, TINY_TEMPLATE, {"chain_length"}) == [(5, "fetch.chain_length")]
    assert failures(spec, TINY_TEMPLATE, {"beast.chain_length"}) == [(5, "fetch.chain_length")]
    assert failures(spec, TINY_TEMPLATE, {"fetch.chain_length"}) == []


def test_removed_must_start_a_status_cell_not_just_appear_in_the_row():
    head = "### hosts\n\n| Key | Type | Note |\n|---|---|---|\n"
    live = head + "| `a.gone` | int | Was it Removed? No, still read |\n"
    assert failures(live, TINY_TEMPLATE) == [(5, "a.gone")]
    prose = live.replace("Was it Removed? No, still read", "Not Removed in code, only renamed")
    assert failures(prose, TINY_TEMPLATE) == [(5, "a.gone")]
    for cell in ("Removed 2026-12-15 (DR-016)", "**Removed 2026-12-15 (DR-016)**"):
        assert failures(live.replace("Was it Removed? No, still read", cell), TINY_TEMPLATE) == []


def test_a_commented_template_line_counts_as_the_template():
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.c` | int |\n| `a.zz` | int |\n"
    assert failures(spec, TINY_TEMPLATE) == [(6, "a.zz")]


def test_a_cell_with_several_keys_is_checked_key_by_key():
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.b`, `a.c` (note) | x |\n"
    assert failures(spec, TINY_TEMPLATE) == []
    spec = "### hosts\n\n| Key | Type |\n|---|---|\n| `a.b`, `a.d` | x |\n"
    assert failures(spec, TINY_TEMPLATE) == [(5, "a.d")]
