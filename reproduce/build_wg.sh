#!/bin/bash
# Whole-genome layer build: one layers.py per chromosome, three at a time.
#
# Three and not eight: chr1/chr2 hold ~2.6 GB each of node sequence plus the
# context dedupe set, and the box has 20 GB to play with. Descending edge order
# so the long poles start first.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
# The code is in the checkout; the data is not, and nothing is written into the
# checkout. Run this from the directory holding the data, or set DATA to it.
PANOFF=${PANOFF:-$HERE/../src/panoff}
DATA=${DATA:-$PWD}
cd "$DATA" || exit 1
mkdir -p wg_layers logs

run_one() {
    local b=$1 e=$2
    /usr/bin/time -f "%e s  %M KB" python3 -I "$PANOFF/layers.py" \
        --pass1 "split/$b.S.gz" --pass1 "split/$b.refW.gz" \
        --pass2 "split/$b.W.gz" \
        --edges-out "wg_layers/$b.edges.fa.gz" \
        --runs-out "wg_layers/$b.runs.fa.gz" \
        --expect-edges "$e" --label "$b" > /dev/null 2> "logs/$b.log"
    local rc=$?
    echo "=== $b rc=$rc  $(grep -c MATCH "logs/$b.log") match-line(s)"
    grep -E "SIZING|accounting|FATAL|s  .* KB" "logs/$b.log"
}
export -f run_one

# edges from the split's own L-line tally, not the release's graph-stats.tsv:
# that file describes the per-chromosome graphs, whose reference paths are cut
# at different node boundaries than the joined whole-genome GBZ.
awk 'NR>1{print $6, $1}' split/split-stats.tsv | sort -rn \
    | awk '{print $2, $1}' \
    | xargs -P 3 -n 2 bash -c 'run_one "$0" "$1"'

echo "### done"
df -h . | tail -1
du -sh wg_layers
