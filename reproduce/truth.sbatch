#!/bin/bash
# Ground-truth scan, one array task per haplotype (assembly) or sample (graph).
#
#   python3 -I make_tasks.py --samples samples.txt --path-stats path-stats.tsv -o tasks.graph.tsv
#   sbatch --array=1-44%12 --export=ALL,TASKS=tasks.graph.tsv,GRAPH=/path/hprc-v1.1-mc-grch38.gbz,MEM_NOTE=graph truth.sbatch
#
#   python3 -I make_tasks.py --manifest all_hprc_assemblies_updated.csv -o tasks.asm.tsv
#   sbatch --array=1-88%20 --export=ALL,TASKS=tasks.asm.tsv truth.sbatch
#
# ENGINE picks the search. The default, scan, is panoff's own scanner. Any
# other name is handed to engine.py, which drives an outside tool through its
# adapter:
#
#   sbatch --array=1-462%32 --export=ALL,TASKS=tasks.asm.tsv,ENGINE=cas-offinder,DEVICE=C,OUTDIR=$PWD/truth_asm_co truth.sbatch
#
# Run every arm with the same ENGINE. The reduction link compares the stack
# against truth from the graph's own paths, and two engines differ at the
# edges of what each accepts, so running one engine on one arm and another on
# the other measures the two tools against each other and calls the result a
# property of the graph. Give each engine its own OUTDIR, because a shard's
# name does not carry the engine and a resumed run would skip the other
# engine's shards as already done.
#
# Memory: the assembly arm needs ~4 GB. The graph arm loads the whole GBZ per
# task -- measured 10-13 GB RSS and ~41 s for the 44-sample v1.1 graph -- so
# ask for 20 GB there and keep the concurrency limit low enough that you are
# not holding 20 x 13 GB of a shared partition. Override with --mem on sbatch.
#
# Disk: an engine arm stages its layer as a plain file (see run_engine), so
# TMPDIR needs ~4 GB free per concurrent task. scan reads a stream and needs
# none.
#
#SBATCH --job-name=crispr-truth
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=4:00:00
#SBATCH --output=logs/truth_%A_%a.out
#SBATCH --error=logs/truth_%A_%a.err

set -euo pipefail

# WD is the data directory (the submit directory by default). PANOFF and
# REPRO are the two code directories of the checkout.
#
# Their defaults are read off this script's own path, which works when it is
# run directly and not when sbatch runs it: SLURM copies the batch script into
# a spool directory, so $0 is that copy and the checkout is nowhere near it.
# The check below turns that into a message naming the variable to set,
# instead of a failure some minutes in.
WD=${WD:-$SLURM_SUBMIT_DIR}
HERE=$(cd "$(dirname "$0")" && pwd)
PANOFF=${PANOFF:-$HERE/../src/panoff}
REPRO=${REPRO:-$HERE}
TASKS=${TASKS:?set TASKS=<task list from make_tasks.py>}
GUIDES=${GUIDES:-$WD/wg.guides.txt}
OUTDIR=${OUTDIR:-$WD/truth}
GRAPH=${GRAPH:-}
# VG names either the vg binary or the built checkout holding it, and both
# forms are in use: the container sets it to the checkout, a person with vg on
# PATH leaves it unset. make_cover.sh and check_env.sh accept both, and a
# directory here used to reach `vg paths` as a command that is not executable.
VG=${VG:-vg}
[ -d "$VG" ] && VG=$VG/bin/vg
MAXMM=${MAXMM:-4}
PAM=${PAM:-NGG}
ENGINE=${ENGINE:-scan}
# Cas-OFFinder's OpenCL device: C for CPU, G for GPU, A for all. The panoff
# image registers a CPU device and no GPU driver, so C is the only one that
# runs there, and the default is G.
DEVICE=${DEVICE:-C}

if [[ "$ENGINE" == scan ]]; then
    need=("$PANOFF/scan.py")
else
    need=("$PANOFF/engine.py" "$REPRO/shard_from_hits.py")
fi
for f in "${need[@]}"; do
    [[ -r "$f" ]] || {
        echo "cannot read $f. Set PANOFF=<checkout>/src/panoff and" >&2
        echo "REPRO=<checkout>/reproduce: sbatch runs a copy of this script" >&2
        echo "from a spool directory, so it cannot find the checkout." >&2
        exit 1; }
done

cd "$WD"
mkdir -p "$OUTDIR" logs

i=${SLURM_ARRAY_TASK_ID:?this script must run as an array job}
line=$(sed -n "${i}p" "$TASKS")
[[ -n "$line" ]] || { echo "no task on line $i of $TASKS" >&2; exit 1; }
IFS=$'\t' read -r label kind arg expect <<<"$line"

final="$OUTDIR/$label.distinct.tsv.gz"
if [[ -s "$final" ]]; then
    echo "[$label] already done, skipping (delete $final to redo)"
    exit 0
fi
# One name per label rather than per process, so a retry of a task truncates
# what the attempt before it left. The trap covers every end but a SIGKILL,
# which is the one a node running out of memory delivers.
tmp="$OUTDIR/.$label.part.tsv"
stage="${TMPDIR:-/tmp}/panoff.$$.$i"
trap 'rm -f "$tmp"; rm -rf "$stage"' EXIT

echo "[$label] kind=$kind arg=$arg expect_bp=$expect engine=$ENGINE host=$(hostname) $(date -Is)"
t0=$SECONDS

# Write this task's sequence to stdout, whatever it is made of. One copy of
# each producer, because both engine paths need the same sequence and the
# curl flags below are the whole truncation guard for a streamed assembly.
produce() {
    case "$kind" in
      fasta)
        [[ -r "$arg" ]] || { echo "[$label] cannot read $arg" >&2; exit 1; }
        if [[ "$arg" == *.gz ]]; then gunzip -c "$arg"; else cat "$arg"; fi
        ;;
      url)
        # Streamed, never staged: 88 v1.1 haplotypes are ~77 GB of gzip, and
        # the scan (~5.5 min) dominates the transfer anyway.
        #
        # Truncation safety here is stronger than --expect-bp, which cannot
        # know an assembly's length in advance: curl --fail exits non-zero on
        # an HTTP error and on a short transfer when Content-Length is known,
        # and gunzip validates the CRC and ISIZE trailer, so a cut stream
        # fails the member. pipefail turns either into a failed task.
        curl --fail --silent --show-error --location --retry 3 \
             --retry-delay 5 --speed-time 120 --speed-limit 10240 "$arg" \
          | gunzip -c
        ;;
      sample|happrefix)
        [[ -n "$GRAPH" ]] || { echo "[$label] set GRAPH= for $kind" >&2; exit 1; }
        # vg paths rejects two selection criteria together, so -H -S is
        # invalid. -S <sample> alone yields that sample's haplotypes (or, for
        # GRCh38 and CHM13, their reference paths -- which is what the truth
        # set wants). -Q <prefix> picks a single haplotype, e.g. 'HG00438#1#'.
        if [[ "$kind" == happrefix ]]; then sel=(-Q "$arg"); else sel=(-S "$arg"); fi
        "$VG" paths -x "$GRAPH" -F "${sel[@]}"
        ;;
      *)
        echo "[$label] unknown kind '$kind'" >&2; exit 1 ;;
    esac
}

# Scan with panoff's own scanner, straight off the producer's pipe.
#
# --expect-bp turns a truncated stream into a failed task instead of a short
# answer. pipefail does the same for a producer that exits non-zero. kind=url
# has no expected length to check against and relies on curl and gunzip.
run_scan() {
    local guard=(--expect-bp "$expect")
    [[ "$kind" == url ]] && guard=()
    if [[ "$kind" == fasta ]]; then
        # Hand the scanner the path rather than the bytes, so the shard
        # records what was read in its #source line.
        [[ -r "$arg" ]] || { echo "[$label] cannot read $arg" >&2; exit 1; }
        python3 -I "$PANOFF/scan.py" "$arg" \
            --guides "$GUIDES" --pam "$PAM" --max-mm "$MAXMM" \
            --distinct --label "$label" "${guard[@]}" -o "$tmp"
    else
        produce | python3 -I "$PANOFF/scan.py" - \
            --guides "$GUIDES" --pam "$PAM" --max-mm "$MAXMM" \
            --distinct --label "$label" "${guard[@]}" -o "$tmp"
    fi
}

# Scan with an outside engine, through engine.py's adapter.
#
# The layer is staged as a plain file first. Cas-OFFinder reads a file it can
# seek in, not a pipe, and it reads only plain FASTA and 2bit -- given
# anything else it writes no output and still exits 0.
#
# Staging costs the --expect-bp guard, which lives in scan.py, so the bases
# are counted back off the staged copy and checked here. Without that a
# producer dying mid-stream is a clean EOF and yields a silently short truth
# shard. The count is the one the scanner would make: every character on a
# sequence line, headers excluded.
run_engine() {
    mkdir -p "$stage"
    local fa="$stage/layer.fa"
    if [[ "$kind" == fasta && "$arg" != *.gz ]]; then
        # Already a plain file the engine can read, so do not copy 3 GB of it.
        [[ -r "$arg" ]] || { echo "[$label] cannot read $arg" >&2; exit 1; }
        fa=$arg
    else
        produce > "$fa"
    fi

    local bp recs
    read -r bp recs < <(awk '/^>/{r++; next} {n+=length($0)} END{print n+0, r+0}' "$fa")
    [[ "$bp" =~ ^[0-9]+$ ]] || { echo "[$label] could not count $fa" >&2; exit 1; }
    if [[ "$expect" != 0 && "$bp" != "$expect" ]]; then
        echo "[$label] read $bp bp, expected $expect; input was truncated" >&2
        exit 1
    fi
    [[ "$bp" -gt 0 ]] || { echo "[$label] staged 0 bp from $arg" >&2; exit 1; }
    echo "[$label] staged $recs records, $bp bp in $((SECONDS - t0)) s"

    python3 -I "$PANOFF/engine.py" --engine "$ENGINE" --device "$DEVICE" \
        --layer "$fa" --guides "$GUIDES" --pam "$PAM" --max-mm "$MAXMM" \
        --tmpdir "$stage" -o "$stage/hits.tsv"
    python3 -I "$REPRO/shard_from_hits.py" "$stage/hits.tsv" \
        --panel "$GUIDES" --pam "$PAM" --max-mm "$MAXMM" \
        --label "$label" --source "$arg" --engine "$ENGINE" \
        --bp "$bp" --records "$recs" -o "$tmp"
}

if [[ "$ENGINE" == scan ]]; then run_scan; else run_engine; fi

[[ -s "$tmp" ]] || { echo "[$label] empty output" >&2; exit 1; }
grep -q '^#distinct' "$tmp" || { echo "[$label] no shard header" >&2; exit 1; }

gzip -1 -c "$tmp" > "$final.part"
mv -f "$final.part" "$final"
echo "[$label] done in $((SECONDS - t0)) s -> $final"
grep '^#' <(zcat "$final") | head -20
