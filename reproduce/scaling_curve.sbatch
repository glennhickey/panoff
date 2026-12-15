#!/bin/bash
#SBATCH --job-name=grefcurve
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=curve.%A_%a.log
# One point of the cover-vs-haplotype-count curve per array task.
#
# Submit against the component the extract job wrote, with the array covering
# every line of points.tsv:
#
#   sbatch --export=ALL,CONTIG=chr6 --array=1-15 curve_contig.sbatch
#
# points.tsv gives each task its haplotype-sample count and seed, so a count
# can appear several times under different seeds: which haplotypes are drawn
# moves the tigs layer by tens of percent at small counts, so a single draw
# per count would report noise as shape.
#
# Every task reuses the component GBWT the extract job serialized. The harness
# rebuilds it only when its own copy is missing, so a symlink is enough, and
# the tasks do not race to write one file.
set -u
# W is the work directory holding the graphs, the image and the outputs. It is
# required rather than defaulted, because a default is one person's path and
# silently writing someone else's layout is worse than stopping.
W=${W:?set W to the work directory, e.g. --export=ALL,W=$PWD}
SIF=${SIF:-$W/sif/panoff.sif}
CONTIG=${CONTIG:?set CONTIG, e.g. --export=ALL,CONTIG=chr6}
BASE=$W/scaling/$CONTIG
GBZ=$BASE/$CONTIG.gref.gbz
# PANOFF is the checkout holding the harness and the checker; POINTS is the
# (count, seed) list, scaling_points.tsv in that checkout by default.
PANOFF=${PANOFF:-$W/panoff}
POINTS=${POINTS:-$PANOFF/reproduce/scaling_points.tsv}

read -r COUNT SEED < <(awk -v i="$SLURM_ARRAY_TASK_ID" 'NR==i {print $1, $2}' "$POINTS")
[ -n "${COUNT:-}" ] || { echo "FATAL: no line $SLURM_ARRAY_TASK_ID in $POINTS"; exit 2; }

PT=$BASE/points/n${COUNT}.s${SEED}
mkdir -p "$PT"
ln -sf "$BASE/full.gbwt" "$PT/full.gbwt"

echo "[$(date +%H:%M:%S)] host $(hostname)  $CONTIG  point: $COUNT sample(s), seed $SEED"

# BIND is the singularity bind list for the filesystems the graphs live on,
# such as "-B /shared -B /data". It is empty by default, because one site's
# mount points are wrong everywhere else; a path that is not bound fails with a
# missing file rather than silently reading the wrong one.
BIND=${BIND:-}
singularity exec --cleanenv $BIND "$SIF" \
  env VG=/opt/vg TMPDIR="$PT/tmp" \
      MAKE_COVER="$PANOFF/scripts/make_cover.sh" \
      COVER_CHECK="$PANOFF/tools/cover_check/cover_check" \
  bash "$PANOFF/scripts/scaling_curve.sh" --gbz "$GBZ" --out "$PT" \
      --counts "$COUNT" --seed "$SEED" --check --threads 8
rc=$?

echo "[$(date +%H:%M:%S)] rc=$rc"
# One shard per point, collated after the array drains. The count and seed are
# repeated here because curve.tsv does not record which draw produced it.
if [ -s "$PT/curve.tsv" ]; then
    awk -v s="$SEED" 'NR>1 {print s "\t" $0}' "$PT/curve.tsv" \
        > "$BASE/points/shard.n${COUNT}.s${SEED}.tsv"
    cat "$BASE/points/shard.n${COUNT}.s${SEED}.tsv"
fi
