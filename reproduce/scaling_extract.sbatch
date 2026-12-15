#!/bin/bash
#SBATCH --job-name=grefextract
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=extract.%j.log
# Pull one chromosome's component out of the whole-genome gref GBZ, so the
# cover-vs-haplotype-count curve can be run at chromosome scale.
#
# Submit with the contig in the environment, which also names the output
# directory, so two chromosomes can be curved side by side:
#
#   sbatch --export=ALL,CONTIG=chr6 extract_contig.sbatch
#
# `vg chunk --gbz --contig` takes the connected component holding the contig
# and writes it as a GBZ, haplotypes and gref paths intact. The gref is
# therefore still the input graph's own, carried through a subgraph: nothing
# here generates a gref, which is a property of the graph and not of panoff.
#
# Minigraph-Cactus puts each chromosome in its own component, so the component
# holding the contig is that chromosome. That is asserted by reading the
# result's paths back rather than assumed: a component holding two chromosomes
# would make every point on the curve wrong in the same direction, which is the
# kind of error a curve hides.
#
# Steps are timed with the shell's own SECONDS. `/usr/bin/time` cannot wrap a
# shell function, and the image has no time binary to call inside it either, so
# peak memory comes from sacct afterwards rather than from here.
set -u
# W is the work directory holding the graphs, the image and the outputs. It is
# required rather than defaulted, because a default is one person's path and
# silently writing someone else's layout is worse than stopping.
W=${W:?set W to the work directory, e.g. --export=ALL,W=$PWD}
SIF=${SIF:-$W/sif/panoff.sif}
# GBZ is the whole-genome gref GBZ the per-contig graphs are cut from. The
# case study used hprc-v2.1-mc-grch38.gref.gbz from the HPRC v2.1 release.
GBZ=${GBZ:?set GBZ to the whole-genome gref GBZ}
CONTIG=${CONTIG:?set CONTIG, e.g. --export=ALL,CONTIG=chr6}
OUT=$W/scaling/$CONTIG
mkdir -p "$OUT/tmp"

# BIND is the singularity bind list for the filesystems the graphs live on,
# such as "-B /shared -B /data". It is empty by default, because one site's
# mount points are wrong everywhere else; a path that is not bound fails with a
# missing file rather than silently reading the wrong one.
BIND=${BIND:-}
run() { singularity exec --cleanenv $BIND "$SIF" \
          env TMPDIR="$OUT/tmp" "$@"; }
timed() { local label=$1; shift; local t0=$SECONDS; "$@"; local rc=$?
          echo "  $label: $((SECONDS - t0)) s (rc=$rc)"; return $rc; }
stamp() { echo "[$(date +%H:%M:%S)] $*"; }

stamp "host $(hostname)  source GBZ $(du -h "$GBZ" | cut -f1)  contig $CONTIG"

stamp "vg chunk --gbz --contig $CONTIG"
timed "vg chunk" run /opt/vg/bin/vg chunk -x "$GBZ" --gbz --contig "$CONTIG" \
    -b "$OUT/chunk"
ls -la "$OUT"/chunk* 2>&1

# vg chunk names its output by component number, not by contig, so find it.
CH=$(ls "$OUT"/chunk*.gbz 2>/dev/null | head -1)
if [ -z "$CH" ]; then
    stamp "FATAL: vg chunk wrote no GBZ"
    exit 1
fi
stamp "component GBZ: $CH  $(du -h "$CH" | cut -f1)"

# What came out. A component holding more than the one chromosome, or holding
# no gref path, invalidates the curve before it is run.
stamp "distinct contigs among the reference paths (should be just $CONTIG)"
run /opt/vg/bin/vg paths -x "$CH" -L -Q GRCh38 2>/dev/null \
    | awk -F'#' '{print $3}' | sed 's/\[.*//' | sort -u | head -10 | sed 's/^/  contig: /'
echo "  gref path count: $(run /opt/vg/bin/vg paths -x "$CH" -L -Q gref_ 2>/dev/null | wc -l)"
run /opt/vg/bin/vg paths -x "$CH" -L -Q gref_ 2>/dev/null | head -3 | sed 's/^/  gref: /'

stamp "samples and haplotypes"
run /opt/vg/bin/vg gbwt -Z "$CH" -S | sed 's/^/  samples: /'
run /opt/vg/bin/vg gbwt -Z "$CH" -H | sed 's/^/  haplotypes: /'
run /opt/vg/bin/vg gbwt -Z "$CH" -S -L > "$OUT/samples.all"
echo "  reference-ish samples: $(grep -cE '^(gref_|GRCh38|CHM13)' "$OUT/samples.all")"
echo "  haplotype samples: $(grep -vcE '^(gref_|GRCh38|CHM13)' "$OUT/samples.all")"

# The one step the whole curve shares, timed here so the curve job knows it.
stamp "serializing the component GBWT (shared by every point on the curve)"
timed "gbwt serialize" run /opt/vg/bin/vg gbwt -Z "$CH" -o "$OUT/full.gbwt" -p
stamp "full.gbwt $(du -h "$OUT/full.gbwt" 2>/dev/null | cut -f1)"

mv -f "$CH" "$OUT/$CONTIG.gref.gbz"
stamp "done: $OUT/$CONTIG.gref.gbz $(du -h "$OUT/$CONTIG.gref.gbz" | cut -f1)"
