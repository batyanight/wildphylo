#!/usr/bin/env bash
# The mechanical part of the writing standard, as a check: patterns a tool can
# find without judgement. The rest needs a reader.
#
#   scripts/check-prose.sh [repo]     default: this repo
#
# Runs over tracked Markdown. Skips fenced code blocks, so a code sample that
# contains a flagged pattern is not a violation.
#
# Why it exists: the specs in #10 were drafted by subagents and arrived
# narrating their own process ("I did not reopen those lines", "reported by
# the verifier") inside documents meant to describe the pipeline. About twenty
# instances were removed by hand. That is a fixed syntactic pattern, so it
# should be a check rather than a rule someone has to remember.
#
# Exit 1 if anything is found, with file:line for each.
set -euo pipefail

REPO="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$REPO"

# Written before this check existed, and carrying prose em dashes that are a
# punctuation cleanup rather than a correctness one. Mixing that rewrite into
# the commit that adds the check would bury both. Tracked separately; the list
# should only ever shrink, and a test pins its contents so it cannot grow
# quietly.
grandfathered='^(docs/DECISIONS\.md|docs/SPEC-eeev\.md)$'

found=0
while IFS= read -r file; do
  grandfather=0
  if grep -Eq "$grandfathered" <<<"$file"; then grandfather=1; fi
  # The two specs cite code by name, because a line number goes stale at the
  # next edit to the file it points into. Decision records are history and
  # keep theirs.
  nolines=0
  if grep -Eq '^docs/SPEC-(config|pipeline)\.md$' <<<"$file"; then nolines=1; fi
  # awk drops fenced code blocks but keeps line numbers.
  # shellcheck disable=SC1111,SC1112  # the curly quotes below are what is being searched for
  hits="$(awk -v grandfather="$grandfather" -v nolines="$nolines" '
    /^[[:space:]]*```/ { fence = !fence; next }
    fence { next }

    # An em dash separating a glossary term from its definition, or a heading
    # from its title, is this repo/s established format (GLOSSARY.md has 104,
    # every DR heading has one). Those are skipped; a prose em dash is not.
    /^- \*\*.*\*\* — / { next }
    /^#+ .*—/          { next }
    /—/ && !grandfather { print FILENAME ":" FNR ": em dash in prose" }

    # Written as alternatives, not a [set]: awk may read byte by byte, and a
    # set would match any character sharing a byte with a curly quote.
    /“|”|‘|’/          { print FILENAME ":" FNR ": curly quote" }

    nolines && /\.py:[0-9]+/ {
      print FILENAME ":" FNR ": line-number citation (cite the function or constant by name)"
    }

    # An agent narrating its own process, or the state of a checkout at the
    # moment of writing. Both go stale and neither belongs in a spec.
    /(^|[^A-Za-z])I (did not|could not|found|read|ran|checked|confirmed|chose|left|added)/ {
      print FILENAME ":" FNR ": first person (an agent narrating itself)"
    }
    /the verifier|the audit said|in this session|my reading|I did not re/ {
      print FILENAME ":" FNR ": reference to the writing process"
    }
    /uncommitted|in the working tree|working-tree/ {
      print FILENAME ":" FNR ": transient repo state (goes stale on commit)"
    }

    {
      low = tolower($0)
      if (match(low, /important to note|worth noting|in order to |serves as|stands as a|delve|testament to/))
        print FILENAME ":" FNR ": stock phrase (" substr(low, RSTART, RLENGTH) ")"
    }
  ' "$file")"
  if [ -n "$hits" ]; then
    echo "$hits"
    found=1
  fi
done < <(git ls-files '*.md')

if [ "$found" -ne 0 ]; then
  echo
  echo "check-prose: a spec states what is true. It does not say who checked it."
  echo "Mark an unverified claim impersonally (\"not reproduced in a run\"), not as"
  echo "something the writer did or did not do."
  exit 1
fi
