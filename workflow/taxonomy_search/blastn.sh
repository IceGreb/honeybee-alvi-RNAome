#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${BLAST_DB:?set BLAST_DB}"
: "${QUERY:?set QUERY}"
: "${SAMPLE:?set SAMPLE}"
: "${THREADS:=16}"

# TODO confirm -max_target_seqs and -max_hsps against the production job
blastn -query "$QUERY" -db "$BLAST_DB" -task blastn-short -word_size 17 \
    -max_target_seqs 1 -max_hsps 1 -num_threads "$THREADS" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids sscinames" \
    -out "${SAMPLE}_blast.tsv"
