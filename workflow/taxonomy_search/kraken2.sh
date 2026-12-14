#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${KRAKEN2_DB:?set KRAKEN2_DB}"
: "${QUERY:?set QUERY}"
: "${SAMPLE:?set SAMPLE}"
: "${THREADS:=16}"

# core_nt build 28122024
kraken2 --db "$KRAKEN2_DB" --confidence 0.05 --threads "$THREADS" \
    --output "${SAMPLE}_kraken_output.txt" "$QUERY"
