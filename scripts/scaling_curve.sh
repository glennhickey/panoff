#!/bin/bash
# How the cover grows with the number of haplotypes in the graph.
#
# Usage: scaling_curve.sh --gbz GRAPH.gbz --out DIR [options]
#
#   --gbz FILE      the graph, as GBZ, carrying gref paths (required)
#   --out DIR       where subset graphs, covers and the TSV go (required)
#   --counts LIST   comma-separated haplotype-sample counts [1,2,5,10,20,42]
#   --seed N        shuffle the sample list with this seed before taking the
#                   first N, so a count can be run as several replicates
#                   [unset: take them in sorted order]
#   --fixed REGEX   samples held in every subset, matched against the whole
#                   name [^(gref_|GRCh38|CHM13)]
#   --check         run cover_check on each subset, proving the cover is still
#                   lossless at that haplotype count
#   --keep-graphs   leave the subset GBZs in place (they are large)
#   --threads N     threads for vg unitigs [8]
#
# Writes DIR/curve.tsv, one row per count.
#
# The gref is the same in every subset, so the gref layer is byte-identical
# across the curve and only the tigs layer moves. That is the point: it
# isolates what each additional haplotype adds in junction sequence, holding
# graph construction and the reference backbone constant. It is not the same
# experiment as building N-assembly pangenomes from scratch with
# Minigraph-Cactus, which would also vary clipping and the graph's topology.
#
# A GBZ's GBWT is compressed and refuses path removal, so the subset is taken
# in three vg invocations: serialize the GBWT out of the GBZ, remove samples
# from the file-loaded copy, then rebuild a GBZ from the original graph and the
# subset GBWT. Only the first depends on the input graph, so it is done once.
#
# `vg gbwt -R` removes a SAMPLE. HPRC samples are diploid, so a count of N
# samples is about 2N haplotype paths; the TSV records both, and the
# haplotype count is what the curve should be read against.
set -euo pipefail

GBZ= OUT= COUNTS=1,2,5,10,20,42 SEED= FIXED='^(gref_|GRCh38|CHM13)'
CHECK=0 KEEP=0 THREADS=8 GUIDE_LEN=20 PAM=NGG

# VG names either the vg binary or the built checkout holding it, as it does
# everywhere else in panoff.
VG=${VG:-vg}
[ -d "$VG" ] && VG=$VG/bin/vg

HERE="$(cd "$(dirname "$0")" && pwd)"
MAKE_COVER=${MAKE_COVER:-$HERE/make_cover.sh}
# cover_check is built where its Makefile puts it, a sibling of scripts/.
COVER_CHECK=${COVER_CHECK:-$HERE/../tools/cover_check/cover_check}

while [ $# -gt 0 ]; do
    case $1 in
        --gbz)          GBZ=$2; shift 2 ;;
        --out)          OUT=$2; shift 2 ;;
        --counts)       COUNTS=$2; shift 2 ;;
        --guide-len)    GUIDE_LEN=$2; shift 2 ;;
        --pam)          PAM=$2; shift 2 ;;
        --seed)         SEED=$2; shift 2 ;;
        --fixed)        FIXED=$2; shift 2 ;;
        --check)        CHECK=1; shift ;;
        --keep-graphs)  KEEP=1; shift ;;
        --threads)      THREADS=$2; shift 2 ;;
        # The header comment is the help text, up to the first line of code,
        # so neither can be edited without the other following.
        -h|--help)      sed -n '2,/^[^#]/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        *) echo "scaling_curve.sh: unknown argument $1" >&2; exit 2 ;;
    esac
done
[ -n "$GBZ" ] || { echo "scaling_curve.sh: --gbz is required" >&2; exit 2; }
[ -s "$GBZ" ] || { echo "scaling_curve.sh: cannot read $GBZ" >&2; exit 2; }
[ -n "$OUT" ] || { echo "scaling_curve.sh: --out is required" >&2; exit 2; }
[ -x "$MAKE_COVER" ] || { echo "scaling_curve.sh: no make_cover.sh at $MAKE_COVER" >&2; exit 2; }
if [ "$CHECK" = 1 ] && [ ! -x "$COVER_CHECK" ]; then
    echo "scaling_curve.sh: --check needs cover_check at $COVER_CHECK" >&2; exit 2
fi

# Absolute before the cd into --out, or a relative graph path stops resolving.
GBZ=$(cd "$(dirname "$GBZ")" && pwd)/$(basename "$GBZ")

# K is guide length plus PAM length, as it is everywhere else in panoff, and
# the same number has to reach make_cover.sh and cover_check. Derived here
# rather than taken as an option so the two cannot disagree.
K=$((GUIDE_LEN + ${#PAM}))

mkdir -p "$OUT"
cd "$OUT"

# Sample names, split into the ones every subset keeps and the ones the curve
# varies. `vg gbwt -S -L` lists samples, and the gref is one of them: dropping
# it would leave `vg unitigs -r` nothing to subtract, turning the tigs layer
# into a copy of the haplotypes.
echo "[curve] reading sample names from $GBZ"
"$VG" gbwt -Z "$GBZ" -S -L > samples.all
grep -E "$FIXED" samples.all | sort > samples.fixed || true
grep -vE "$FIXED" samples.all | sort > samples.hap
n_fixed=$(wc -l < samples.fixed)
n_hap=$(wc -l < samples.hap)
echo "[curve] $n_hap haplotype sample(s) to vary, $n_fixed held fixed:" \
     "$(tr '\n' ' ' < samples.fixed)"
if [ "$n_fixed" = 0 ]; then
    echo "scaling_curve.sh: no sample matches --fixed '$FIXED', so no gref" >&2
    echo "would survive subsetting. Check the gref's sample name against" >&2
    echo "samples.all." >&2
    exit 3
fi

# The order the counts draw from. Sorted is reproducible but arbitrary; a seed
# gives an independent draw, so the same count can be run several times to see
# how much of the curve is which haplotypes rather than how many.
# Python's Mersenne Twister rather than `sort -R`, whose order depends on the
# coreutils build: a replicate has to be reproducible by someone else's
# machine, and a seed that means something different there is worse than no
# seed at all.
if [ -n "$SEED" ]; then
    python3 -I -c '
import random, sys
names = [l.rstrip("\n") for l in open(sys.argv[1]) if l.strip()]
random.Random(int(sys.argv[2])).shuffle(names)
sys.stdout.write("".join(n + "\n" for n in names))
' samples.hap "$SEED" > samples.order
    echo "[curve] sample order shuffled with seed $SEED"
else
    cp samples.hap samples.order
fi

# One serialization of the full GBWT, reused by every count: it depends on the
# input graph alone.
if [ ! -s full.gbwt ]; then
    echo "[curve] serializing the GBWT out of the GBZ (once)"
    "$VG" gbwt -Z "$GBZ" -o full.gbwt
fi

printf 'n_samples\tn_hap_paths\tgref_bp\tgref_records\ttigs_bp\ttigs_records\ttigs_unanchored\tcover_bp\ttigs_share\tcheck\n' > curve.tsv

for n in ${COUNTS//,/ }; do
    if [ "$n" -gt "$n_hap" ]; then
        echo "[curve] skipping n=$n: the graph has only $n_hap haplotype samples"
        continue
    fi
    tag="n$n"
    echo "=== [curve] $tag"

    # Remove every haplotype sample past the first n. The fixed ones are never
    # named here, so they stay.
    head -n "$n" samples.order > "$tag.keep"
    tail -n +"$((n + 1))" samples.order > "$tag.drop"
    args=()
    while read -r s; do args+=(-R "$s"); done < "$tag.drop"
    if [ "${#args[@]}" -gt 0 ]; then
        "$VG" gbwt full.gbwt "${args[@]}" -o "$tag.gbwt"
    else
        cp full.gbwt "$tag.gbwt"
    fi
    "$VG" gbwt -x "$GBZ" "$tag.gbwt" -g "$tag.gbz"

    # What the subset actually contains, read back rather than assumed: -R on a
    # name no sample carries is not an error, so a typo would otherwise show up
    # as a flat spot in the curve.
    hap_paths=$("$VG" gbwt -Z "$tag.gbz" -H 2>/dev/null | tr -dc '0-9')
    kept=$("$VG" gbwt -Z "$tag.gbz" -S 2>/dev/null | tr -dc '0-9')
    echo "[curve] $tag: $kept sample(s), $hap_paths haplotype(s) in the GBWT"

    VG="$VG" "$MAKE_COVER" --gbz "$tag.gbz" --out-prefix "$tag" \
        --guide-len "$GUIDE_LEN" --pam "$PAM" --threads "$THREADS"

    # Bases and records per layer. An unanchored tig is marked `*` in its FASTA
    # description, written `*:<length>I` up to vg 1.78.0 and bare from vg
    # 1.79.0, so both are counted by the star alone rather than by the colon or
    # by field count. A description is a present field either way, never a
    # missing one.
    read -r gref_bp gref_rec < <(awk '/^>/ {r++; next} {b+=length($0)} END {print b+0, r+0}' "$tag.gref.fa")
    read -r tigs_bp tigs_rec unanch < <(awk '
        /^>/ { r++; if ($2 ~ /^\*/) u++; next }
        { b += length($0) }
        END { print b+0, r+0, u+0 }' "$tag.tigs.fa")
    cover_bp=$((gref_bp + tigs_bp))
    share=$(awk -v t="$tigs_bp" -v c="$cover_bp" 'BEGIN {printf "%.4f", c ? t/c : 0}')

    verdict=skipped
    if [ "$CHECK" = 1 ]; then
        if "$COVER_CHECK" -k "$K" "$tag.gbz" "$tag.gref.fa" "$tag.tigs.fa" > "$tag.check.log" 2>&1; then
            verdict=PASS
        else
            verdict=FAIL
        fi
        echo "[curve] $tag cover_check: $verdict"
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$n" "$hap_paths" "$gref_bp" "$gref_rec" "$tigs_bp" "$tigs_rec" \
        "$unanch" "$cover_bp" "$share" "$verdict" >> curve.tsv

    [ "$KEEP" = 1 ] || rm -f "$tag.gbz" "$tag.gbwt"
done

echo
echo "### curve.tsv"
column -t curve.tsv
