#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${READS:?set READS}"
: "${SAMPLE:?set SAMPLE}"
: "${STAR_INDEX:?set STAR_INDEX}"
: "${BEE_FASTA:?set BEE_FASTA}"
: "${HUMAN_FASTA:?set HUMAN_FASTA}"
: "${VIRAL_FASTA:?set VIRAL_FASTA}"
: "${THREADS:=8}"
: "${ADAPTER_ARGS:=}"   # TODO adapter is not given in the methods

cutadapt -q 30 $ADAPTER_ARGS -j "$THREADS" -o "${SAMPLE}.trim.fq.gz" "$READS"

# TODO methods say "same manner as total RNA"; confirm STAR and BBSplit arguments
STAR --runThreadN "$THREADS" --genomeDir "$STAR_INDEX" \
    --readFilesIn "${SAMPLE}.trim.fq.gz" --readFilesCommand zcat \
    --alignEndsType EndToEnd --outFilterMismatchNmax 2 --outFilterMultimapNmax 1000 \
    --outFilterMultimapScoreRange 0 --outFilterMatchNmin 16 --alignIntronMax 0 \
    --outFilterScoreMinOverLread 0 --outFilterMatchNminOverLread 0 \
    --alignSJDBoverhangMin 3 --alignTranscriptsPerReadNmax 100000 \
    --outReadsUnmapped Fastx --outFileNamePrefix "${SAMPLE}_"

bbsplit.sh in="${SAMPLE}_Unmapped.out.mate1" ref="$BEE_FASTA,$VIRAL_FASTA,$HUMAN_FASTA" \
    outu="${SAMPLE}.clean.fq" refstats="${SAMPLE}.refstats.txt" \
    minid=0.93 k=15 maxindel=200k ambig2=split
