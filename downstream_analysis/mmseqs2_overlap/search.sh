#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${QUERY:?set QUERY}"
: "${TARGET:?set TARGET}"
: "${OUT:?set OUT}"
: "${TMPDIR:?set TMPDIR}"

# inputs: representative sequences with >=5 duplicates
mmseqs easy-search "$QUERY" "$TARGET" "$OUT" "$TMPDIR" \
    --min-seq-id 0.95 -k 4 --search-type 3 --cov-mode 2 -c 0.90 --alignment-mode 3
