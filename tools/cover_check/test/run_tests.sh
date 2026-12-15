#!/usr/bin/env bash
# Compare cover_check with brute_force.py on a small graph, for many covers and K.
#
# Usage: run_tests.sh PATH/TO/cover_check PATH/TO/vg
#
# tiny.gfa has a SNP, a run of N, an insertion, a deletion, a path that visits
# a node in reverse, a reference path on a P line, and a 12 bp path on a
# component of its own. vg turns it into a GBZ. For each cover below and each
# K, the report of cover_check, without its graph_windows_read row, must equal
# the report of brute_force.py line for line, with the same exit status.
#
# Two further checks need inputs this comparison does not cover. A graph that
# holds the cover's own fragments as paths must give the same answer as one
# that does not. And a record longer than one 1 Mbp piece must come out right,
# which long_record_test.sh checks, because nothing here is long enough to be
# cut into pieces at all.
set -euo pipefail
CHECK=$(realpath "$1")
VG=$(realpath "$2")
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

"$VG" gbwt -G "$HERE/tiny.gfa" -g tiny.gbz 2> vg.log
python3 -I "$HERE/brute_force.py" spell "$HERE/tiny.gfa" > paths.fa

# Every path, one record each.
cp paths.fa exact.fa
# The same records over two files, the first one gzipped.
head -n 4 paths.fa | gzip > split1.fa.gz
tail -n +5 paths.fa > split2.fa
# Lower case, R in place of N, CRLF line ends, 7 bases to a line.
awk '/^>/ { printf "%s\r\n", $0; next }
     { s = tolower($0); gsub(/n/, "R", s)
       for (i = 1; i <= length(s); i += 7) printf "%s\r\n", substr(s, i, 7) }' paths.fa > messy.fa
# Trailing spaces and tabs, which are stripped, and a lone carriage return
# inside a line, which stays and counts as an N.
awk '/^>/ { print; next } { print $0 "  \t" }' paths.fa > spaced.fa
awk '/^>/ { print; next } { print substr($0, 1, 5) "\r" substr($0, 6) }' paths.fa > innercr.fa
# Each path cut into 30 bp pieces that overlap by 26 bp, so every window of
# length 27 or less lies in a piece.
awk '/^>/ { name = substr($0, 2); next }
     { for (i = 1; i <= length($0); i += 4) {
         printf ">%s_%d\n%s\n", name, i, substr($0, i, 30)
         if (i + 30 > length($0)) break } }' paths.fa > pieces.fa
# Every path but the one that visits node 6 in reverse.
awk '/^>/ { keep = ($0 != ">HG1#2#chr1") } keep' paths.fa > drop.fa
# A record that joins the start of REF to the end of HG1#2, and a record of 3 bp.
{ echo ">chimera"; echo "$(sed -n 2p paths.fa | cut -c1-12)$(sed -n 6p paths.fa | rev | cut -c1-12 | rev)"
  echo ">short"; echo "ACG"; } > chimera.fa
: > empty.fa

COVERS=("exact.fa" "split1.fa.gz split2.fa" "messy.fa" "spaced.fa" "innercr.fa" "pieces.fa"
        "drop.fa" "exact.fa chimera.fa" "drop.fa chimera.fa" "empty.fa")
# The exit status each cover must give at K=23, so that the comparison cannot
# pass by both programs calling everything equal. innercr.fa fails because the
# carriage return turns one base into an N.
EXPECTED_AT_23=(0 0 0 0 1 0 1 1 1 1)
failures=0
runs=0
for k in 1 2 3 5 11 23 27; do
  for c in "${!COVERS[@]}"; do
    cover=${COVERS[$c]}
    # shellcheck disable=SC2086  # A cover may name several files.
    check_status=0; "$CHECK" -k "$k" -e 3 -t 2 tiny.gbz $cover > check.out 2> check.err || check_status=$?
    # shellcheck disable=SC2086
    brute_status=0; python3 -I "$HERE/brute_force.py" compare "$k" "$HERE/tiny.gfa" $cover > brute.out || brute_status=$?
    runs=$((runs + 1))
    if ! diff <(grep -v '^graph_windows_read' check.out) brute.out > diff.out || [ "$check_status" != "$brute_status" ]; then
      failures=$((failures + 1))
      echo "FAIL K=$k cover=($cover): status $check_status vs $brute_status"
      cat diff.out check.err
    elif [ "$k" = 23 ] && [ "$check_status" != "${EXPECTED_AT_23[$c]}" ]; then
      failures=$((failures + 1))
      echo "FAIL K=23 cover=($cover): status $check_status, expected ${EXPECTED_AT_23[$c]}"
    fi
  done
done

# Threads change nothing in the report, examples included.
"$CHECK" -k 5 -t 1 tiny.gbz drop.fa chimera.fa > t1.out || true
"$CHECK" -k 5 -t 4 tiny.gbz drop.fa chimera.fa > t4.out || true
runs=$((runs + 1))
if ! cmp -s t1.out t4.out; then failures=$((failures + 1)); echo "FAIL: -t 1 and -t 4 differ"; fi

# A gref-bearing graph, which is what vg paths -u writes and the usual input,
# must give the same answer as the same graph without the gref paths: a
# fragment is an interval of a path, so it spells no window that path does not.
# Here the reference path is copied under a gref_ name, which is the shape vg
# paths -u produces.
awk -F'\t' 'BEGIN{OFS="\t"} {print} $1=="P" && $2=="REF" {$2="gref_REF"; print}' \
    "$HERE/tiny.gfa" > gref.gfa
"$VG" gbwt -G gref.gfa -g gref.gbz 2>> vg.log
"$CHECK" tiny.gbz exact.fa > plain.out 2> plain.err || true
status=0; "$CHECK" gref.gbz exact.fa > gref.out 2> gref.err || status=$?
runs=$((runs + 1))
# PHANTOM_SCOPE is left out of this comparison, because it is the one field
# that has to differ: it reports which of the two graphs was read, and the
# next check is what tests it.
answer() { grep -v '^graph_windows_read' "$1" | sed 's/ PHANTOM_SCOPE=[^ ]*//'; }
if [ "$status" != 0 ] || ! diff <(answer plain.out) <(answer gref.out) > gref.diff; then
  failures=$((failures + 1))
  echo "FAIL: a gref path in the graph changed the answer (status $status)"
  cat gref.diff gref.err
fi
# The run has to say that it read a gref-bearing graph, since that is what
# decides whether PHANTOM covers the gref as well as the tigs. It says so
# twice: in a notice on stderr, and on the verdict line, which is the line a
# reader is likely to keep on its own.
runs=$((runs + 1))
if ! grep -q "named gref_\*" gref.err || ! grep -q "PHANTOM cannot see" gref.err; then
  failures=$((failures + 1)); echo "FAIL: the gref paths were not reported"; cat gref.err
fi
runs=$((runs + 1))
if ! grep -q '^VERDICT .*PHANTOM_SCOPE=whole-cover$' plain.out \
   || ! grep -q '^VERDICT .*PHANTOM_SCOPE=tigs-only-graph-carries-gref$' gref.out; then
  failures=$((failures + 1))
  echo "FAIL: the verdict line does not say which graph PHANTOM was tested on"
  grep '^VERDICT' plain.out gref.out
fi

# Usage and input errors give status 2.
printf 'ACGT\n>x\nACGT\n' > headless.fa
gzip -c exact.fa > hidden_gzip.fa
for args in "-k 28 tiny.gbz exact.fa" "-k 0 tiny.gbz exact.fa" "-t 0 tiny.gbz exact.fa" "tiny.gbz" \
            "tiny.gbz headless.fa" "tiny.gbz no_such.fa" "no_such.gbz exact.fa" "exact.fa exact.fa" \
            "tiny.gbz hidden_gzip.fa"; do
  status=0
  # shellcheck disable=SC2086
  "$CHECK" $args > /dev/null 2>&1 || status=$?
  runs=$((runs + 1))
  if [ "$status" != 2 ]; then failures=$((failures + 1)); echo "FAIL: cover_check $args gave status $status, not 2"; fi
done

echo "$runs runs, $failures failures"
[ "$failures" = 0 ]
"$HERE/long_record_test.sh" "$CHECK" "$VG"
