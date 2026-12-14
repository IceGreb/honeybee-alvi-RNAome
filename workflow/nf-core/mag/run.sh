#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail
: "${PROFILE:?set PROFILE}"

# TODO add the site config used on the cluster with -c
nextflow run nf-core/mag -r 3.3.1 -profile "$PROFILE" -params-file params.yml
