#!/usr/bin/env bash
# Check cover_check on a record longer than one 1 Mbp piece, so that the code
# that cuts a record into overlapping pieces runs at all.
#
# Usage: long_record_test.sh PATH/TO/cover_check PATH/TO/vg
#
# A random 2.2 Mbp path is its own cover, so every 23-window of the graph is
# in the cover and the run must pass with 2,199,978 windows. One substitution
# inside the K-1 overlap of the first two pieces must then give exactly 23
# MISSING and 23 PHANTOM. A piece boundary that overlapped by the wrong number
# of bases would drop or repeat windows there, which these two counts catch.
set -euo pipefail
CHECK=$(realpath "$1")
VG=$(realpath "$2")
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
python3 -I - <<'EOF'
import random
rng = random.Random(7)
s = "".join(rng.choice("ACGT") for _ in range(2_200_000))
with open("long.gfa", "w") as f:
    f.write("H\tVN:Z:1.1\nS\t1\t%s\nW\tL\t1\tchr\t0\t%d\t>1\n" % (s, len(s)))
with open("long.fa", "w") as f:
    f.write(">long\n%s\n" % s)
j = (1 << 20) - 10
with open("long.sub.fa", "w") as f:
    f.write(">long\n%s%s%s\n" % (s[:j], "C" if s[j] != "C" else "A", s[j + 1:]))
EOF
"$VG" gbwt -G long.gfa -g long.gbz 2> vg.log
failures=0
status=0; "$CHECK" -t 3 long.gbz long.fa > a.out 2> /dev/null || status=$?
grep -q '^cover_windows *2199978 ' a.out && grep -q '^VERDICT PASS ' a.out && [ "$status" = 0 ] \
  || { failures=$((failures + 1)); echo "FAIL: long record as its own cover"; cat a.out; }
status=0; "$CHECK" -t 3 long.gbz long.sub.fa > b.out 2> /dev/null || status=$?
grep -q '^VERDICT FAIL K=23 MISSING=23 PHANTOM=23 ' b.out && [ "$status" = 1 ] \
  || { failures=$((failures + 1)); echo "FAIL: substitution in the overlap of two pieces"; cat b.out; }
echo "long record: 2 runs, $failures failures"
[ "$failures" = 0 ]
