#!/usr/bin/env bash
# TEMPLATE: rebuilt from the manuscript methods, not the script that was run.
set -euo pipefail

# TODO record the download date
update_blastdb.pl --decompress core_nt
update_blastdb.pl --decompress taxdb
