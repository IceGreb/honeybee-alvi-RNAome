#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${QUERY:?set QUERY}"
: "${SAMPLE:?set SAMPLE}"
: "${RFAM_CM:?set RFAM_CM}"
: "${RFAM_CLANIN:?set RFAM_CLANIN}"
: "${THREADS:=30}"

# Z = 2 x total query nucleotides, in Mb. RISC input is restricted to 18-35 nt
Z=$(awk '!/^>/{n+=length($0)} END{printf "%.6f", 2*n/1e6}' "$QUERY")

# TODO confirm whether --oskip was used to drop clan-overlapped hits
cmscan --cpu "$THREADS" -Z "$Z" --default --fmt 2 --clanin "$RFAM_CLANIN" \
    --tblout "${SAMPLE}.rfam.tblout" -o /dev/null "$RFAM_CM" "$QUERY"
