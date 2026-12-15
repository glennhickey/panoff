#!/bin/bash
# Scan the whole-genome non-reference layers with the guide panel.
#
# --pack is not optional here: the edge layer is ~100 M records of 44 bp, and
# per-record numpy overhead dominates everything else without it (36x measured
# on chrY). It finds the same hits, and writes them grouped by buffer rather
# than by record, so the rows come out in a different order.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
# The code is in the checkout; the data is not, and nothing is written into the
# checkout. Run this from the directory holding the data, or set DATA to it.
PANOFF=${PANOFF:-$HERE/../src/panoff}
DATA=${DATA:-$PWD}
cd "$DATA" || exit 1
mkdir -p hits_wg logs
GUIDES=${GUIDES:-wg.guides.txt}

scan_one() {
    local f=$1
    local b rc
    b=$(basename "$f" .fa.gz)
    python3 -I "$PANOFF/scan.py" "$f" --guides "$GUIDES" --pack 32000000 \
        -o "hits_wg/$b.tsv" 2>> "logs/scan.$b.log"
    rc=$?
    # A scan that fails leaves no table, so there is no line count to report
    # and nothing for a later step to take for a complete shard.
    if [ "$rc" = 0 ]; then
        echo "$b rc=0 $(wc -l < "hits_wg/$b.tsv") lines"
    else
        echo "$b rc=$rc FAILED, see logs/scan.$b.log" >&2
    fi
}
export -f scan_one
export GUIDES

ls -S wg_layers/*.fa.gz | xargs -P 4 -n 1 bash -c 'scan_one "$0"'

echo "### scanned"
du -sh hits_wg
