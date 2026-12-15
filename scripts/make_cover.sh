#!/bin/bash
# Assemble the two FASTAs to scan from a graph that already carries a gref.
#
# Usage: make_cover.sh --gbz GRAPH.gbz [options]
#
#   --gbz FILE        the graph, as GBZ, carrying gref paths (required)
#   --guide-len N     protospacer length [20]
#   --pam STR         PAM, used for its length only [NGG]
#   --gref-prefix STR name prefix selecting the gref paths [gref_]
#   --out-prefix STR  prefix for the outputs [the graph's basename]
#   --threads N       threads for vg unitigs [8]
#
# Writes PREFIX.gref.fa, PREFIX.tigs.fa and PREFIX.tigs.gaf. Scan both FASTAs:
# together they spell
# every window of every haplotype in the graph, and neither does alone.
#
# The gref cover is a property of the input graph, not something this script
# makes. `cactus-graphmap-join --gref` writes one, and so does `vg paths -u`;
# an HPRC release ships the gref graph and its segs table side by side. The
# segs table is likewise an input: gref_report.py reads it to place a hit, and
# whoever built the gref wrote it.
#
# K is guide length plus PAM length, and is not a free parameter. A junction
# tig carries only K-1 bases of flank, so a cover built at one K does not hold
# every window of a longer one: scanning or checking above the K the tigs were
# built with silently loses hits. So this script derives K rather than taking
# it, and prints it.
#
# Needs a vg with `vg unitigs`, which is in vg 1.79.0 and later.
set -euo pipefail

GBZ= GUIDE_LEN=20 PAM=NGG GREF_PREFIX=gref_ PREFIX= THREADS=8

# VG names either the vg binary or the built checkout holding it. Both forms
# are in use -- the Makefile and the container set it to the checkout, a person
# with vg on PATH leaves it unset -- and a directory here used to fail as
# "this vg has no 'unitigs' subcommand", which sends the reader off to build a
# vg they already have. check_env.sh accepts both for the same reason.
VG=${VG:-vg}
[ -d "$VG" ] && VG=$VG/bin/vg
while [ $# -gt 0 ]; do
    case $1 in
        --gbz)          GBZ=$2; shift 2 ;;
        --guide-len)    GUIDE_LEN=$2; shift 2 ;;
        --pam)          PAM=$2; shift 2 ;;
        --gref-prefix)  GREF_PREFIX=$2; shift 2 ;;
        --out-prefix)   PREFIX=$2; shift 2 ;;
        --threads)      THREADS=$2; shift 2 ;;
        -h|--help)      sed -n '2,29p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "make_cover.sh: unknown argument $1" >&2; exit 2 ;;
    esac
done
[ -n "$GBZ" ] || { echo "make_cover.sh: --gbz is required" >&2; exit 2; }
[ -s "$GBZ" ] || { echo "make_cover.sh: cannot read $GBZ" >&2; exit 2; }
[ -n "$PREFIX" ] || PREFIX=$(basename "$GBZ" .gbz)

K=$((GUIDE_LEN + ${#PAM}))
if [ "$K" -lt 1 ] || [ "$K" -gt 27 ]; then
    echo "make_cover.sh: K is $K, and must be 1 to 27: a window is a base-5" >&2
    echo "number in 63 bits, which is what lets a window and its reverse" >&2
    echo "complement count as one." >&2
    exit 2
fi

# Fail here rather than four minutes in, when `vg unitigs` turns out to be
# missing. This is the one dependency a released vg does not satisfy.
#
# The help is captured rather than piped, because vg writes it to stderr and
# exits non-zero, which under pipefail makes any such test look like a failure.
main_help=$("$VG" help 2>&1 || true)
case $main_help in
    *"-- unitigs"*) ;;
    *)
    echo "make_cover.sh: this vg has no 'unitigs' subcommand, which builds" >&2
    echo "the junction tigs. It needs vg 1.79.0 or later. Upgrade vg, or run" >&2
    echo "the panoff container, which pins one. See README.md." >&2
    exit 2 ;;
esac

echo "make_cover.sh: $GBZ, guide ${GUIDE_LEN} + PAM $PAM, so K=$K"

echo "[1/2] vg paths -F (the gref FASTA)"
"$VG" paths -x "$GBZ" -F -Q "$GREF_PREFIX" > "$PREFIX.gref.fa"

# An empty FASTA here means the graph has no gref, which is the one mistake
# this script cannot do anything about. Say so now: `vg unitigs -r` would
# otherwise run to completion and emit a tig for every window in the graph,
# which looks like a cover and is merely a copy of the haplotypes.
if ! grep -q '^>' "$PREFIX.gref.fa"; then
    echo "make_cover.sh: no path in $GBZ has the prefix '$GREF_PREFIX', so" >&2
    echo "this graph carries no gref cover. Build the graph with" >&2
    echo "'cactus-graphmap-join --gref', add a cover with 'vg paths -u', or" >&2
    echo "pass --gref-prefix if yours are named something else." >&2
    exit 3
fi

# -r leaves out the k-mers the gref already spells, so the tigs complement it
# rather than repeating it. --gaf is what carries each tig's placement with its
# CIGAR: the FASTA description holds the region alone from vg 1.79.0 on, and
# gref_report.py cannot turn a tig offset into a gref offset without the CIGAR.
echo "[2/2] vg unitigs -k $K -r --gaf (the junction tigs and their placements)"
"$VG" unitigs -k "$K" -r -g "$PREFIX.tigs.gaf" -t "$THREADS" -p "$GBZ" \
    > "$PREFIX.tigs.fa"

cat <<EOF

made at K=$K:
  $PREFIX.gref.fa   $(grep -c '^>' "$PREFIX.gref.fa") records, the gref cover
  $PREFIX.tigs.fa   $(grep -c '^>' "$PREFIX.tigs.fa") records, the junction tigs
  $PREFIX.tigs.gaf  where each tig lies on the gref, for gref_report.py

Scan both FASTAs with the same guide panel, and pass -k $K to cover_check.
Give gref_report.py $PREFIX.tigs.gaf as --tigs-gaf to place a hit in a tig.
The segs table that gref_report.py needs comes with the gref, not from here.
EOF
