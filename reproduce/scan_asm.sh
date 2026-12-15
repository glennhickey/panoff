#!/bin/bash
# Scan each chr20 assembly into a distinct-target shard (the Test B truth).
# C must be exported: `bash -c` children inherit exported functions but not
# plain shell variables, and an empty $C silently becomes `python3 -I /scan.py`.
set -u
export C=${PANOFF:-$(cd "$(dirname "$0")/../src/panoff" && pwd)}
one() {
    f=$1; b=$(basename "$f" _chr20.fa.gz)
    if [[ "$b" == "_MINIGRAPH_" ]]; then
        echo "skip $b (minigraph backbone, not a genome)"; return 0
    fi
    if python3 -I "$C/scan.py" "$f" --guides guides.txt --distinct \
            --label "$b" -o "truth_asm/$b.tsv" 2>"logs/$b.err"; then
        echo "ok $b"
    else
        echo "FAIL $b: $(tail -1 "logs/$b.err")" >&2; return 1
    fi
}
export -f one
mkdir -p truth_asm logs
ls asm/*_chr20.fa.gz | xargs -P 4 -n 1 bash -c 'one "$0"'
