#!/bin/bash
# Stands in for a third-party engine, to exercise the no-code adapter path.
# Deliberately awkward in the four ways real engines differ: its own column
# order, 1-based positions, a header line, and no matched-sequence column.
#
# pipefail, and bash for it: awk exits 0 on an empty stream, so without it a
# scanner that dies leaves a table of one header line and the run reads as an
# engine that found nothing.
set -eo pipefail
fa=$1; guides=$2; out=$3; pam=$4; maxmm=$5
python3 -I "$(dirname "$0")/scan.py" "$fa" --guides "$guides" \
        --pam "$pam" --max-mm "$maxmm" -o - \
  | awk -F'\t' 'BEGIN{OFS="\t"; print "chrom","pos","crrna","nmm","dir"}
                !/^#/{print $2, $3+1, $1, $6, $4}' > "$out"
