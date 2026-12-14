#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${R1:?set R1}"
: "${R2:?set R2}"
: "${SAMPLE:?set SAMPLE}"
: "${BEE_INDEX:?set BEE_INDEX}"
: "${THREADS:=8}"

fastp -i "$R1" -I "$R2" -o "${SAMPLE}_1.trim.fq.gz" -O "${SAMPLE}_2.trim.fq.gz" \
    -g -q 5 -u 50 -n 15 -l 150 --overlap_diff_limit 1 --overlap_diff_percent_limit 10 \
    -w "$THREADS" -j "${SAMPLE}.fastp.json" -h "${SAMPLE}.fastp.html"

# TODO confirm how unmapped pairs were extracted
bowtie2 --end-to-end --very-sensitive -p "$THREADS" -x "$BEE_INDEX" \
    -1 "${SAMPLE}_1.trim.fq.gz" -2 "${SAMPLE}_2.trim.fq.gz" \
    --un-conc-gz "${SAMPLE}_%.hostfree.fq.gz" -S /dev/null
