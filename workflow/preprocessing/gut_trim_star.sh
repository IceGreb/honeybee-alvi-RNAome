#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${R1:?set R1}"
: "${R2:?set R2}"
: "${SAMPLE:?set SAMPLE}"
: "${STAR_INDEX:?set STAR_INDEX}"
: "${THREADS:=8}"

trim_galore --paired --quality 20 -e 0.1 --stringency 1 --trim-n --length 18 \
    --basename "$SAMPLE" "$R1" "$R2"

STAR --runThreadN "$THREADS" --genomeDir "$STAR_INDEX" \
    --readFilesIn "${SAMPLE}_val_1.fq.gz" "${SAMPLE}_val_2.fq.gz" --readFilesCommand zcat \
    --outFilterMultimapNmax 20 --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.04 \
    --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
    --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --sjdbScore 1 \
    --outReadsUnmapped Fastx --outFileNamePrefix "${SAMPLE}_"
