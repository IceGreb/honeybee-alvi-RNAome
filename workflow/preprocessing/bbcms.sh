#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${R1:?set R1}"
: "${R2:?set R2}"
: "${SAMPLE:?set SAMPLE}"

bbcms.sh in1="$R1" in2="$R2" out1="${SAMPLE}_1.norm.fq.gz" out2="${SAMPLE}_2.norm.fq.gz" \
    mincount=2 highcountfraction=0.6
