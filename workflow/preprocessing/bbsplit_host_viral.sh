#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
# TODO confirm: the pipeline params run one pass (bee, viral, human) at minid=0.93
set -euo pipefail
: "${R1:?set R1}"
: "${SAMPLE:?set SAMPLE}"
: "${BEE_FASTA:?set BEE_FASTA}"
: "${HUMAN_FASTA:?set HUMAN_FASTA}"
: "${VIRAL_FASTA:?set VIRAL_FASTA}"
: "${R2:=}"   # empty for single-end

pass() {  # ref minid in1 in2 prefix
    if [[ -n "$4" ]]; then io=(in1="$3" in2="$4" outu1="$5_1.fq" outu2="$5_2.fq")
    else io=(in="$3" outu="$5.fq"); fi
    bbsplit.sh "${io[@]}" ref="$1" refstats="$5.refstats.txt" \
        minid="$2" k=15 maxindel=200k ambig2=split
}

pass "$BEE_FASTA,$HUMAN_FASTA" 0.96 "$R1" "$R2" "${SAMPLE}.hostfree"
if [[ -n "$R2" ]]; then
    pass "$VIRAL_FASTA" 0.93 "${SAMPLE}.hostfree_1.fq" "${SAMPLE}.hostfree_2.fq" "${SAMPLE}.clean"
else
    pass "$VIRAL_FASTA" 0.93 "${SAMPLE}.hostfree.fq" "" "${SAMPLE}.clean"
fi
