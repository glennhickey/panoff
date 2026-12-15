#!/usr/bin/env python3
"""
Split one whole-genome GFA stream into per-chromosome pieces.

Why a split at all: the layer build holds node sequences plus a dedupe set, and
neither fits genome-wide. Per chromosome both are ~1/24 the size, and the
chromosomes are independent components so nothing is lost by cutting there.

Why three files per chromosome: the build's first pass wants S lines and the
reference walk, its second pass wants the haplotype walks. The walks outnumber
the sequence ten to one, so keeping them apart means neither pass reads the
other's bulk.

L lines are dropped -- adjacencies are recovered from the walks -- but counted,
because ref_adj + novel_adj must equal the edge count exactly and that is the
check that the split did not strand a node away from a walk that needs it.

  vg view -g whole.gbz | split_gfa.py --ranges r.tsv --outdir d
"""
import argparse
import gzip
import os
import re
import sys
import time
from bisect import bisect_right

_FIRST = re.compile(rb"^[><](\d+)")
_LEAD = re.compile(rb"^(\d+)")


def load_intervals(path):
    """-> (sorted starts, bucket per start). Unplaced contigs share one id
    region and overlap each other there, so they merge into a single interval;
    the primary chromosomes are disjoint and stay as they are."""
    prim = []
    other_lo = other_hi = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            contig, steps, mn, mx, bucket = line.rstrip("\n").split("\t")
            mn, mx = int(mn), int(mx)
            if bucket == "other":
                other_lo = mn if other_lo is None else min(other_lo, mn)
                other_hi = mx if other_hi is None else max(other_hi, mx)
            else:
                prim.append((mn, mx, bucket))
    iv = [(mn, bucket) for mn, mx, bucket in prim]
    if other_lo is not None:
        iv.append((other_lo, "other"))
    iv.sort()
    return [x[0] for x in iv], [x[1] for x in iv]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranges", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--ref-sample", default="GRCh38")
    args = ap.parse_args()

    starts, buckets = load_intervals(args.ranges)
    os.makedirs(args.outdir, exist_ok=True)
    ref = args.ref_sample.encode()

    names = sorted(set(buckets))
    out = {}
    for b in names:
        out[b] = (
            gzip.open(os.path.join(args.outdir, f"{b}.S.gz"), "wb", 1),
            gzip.open(os.path.join(args.outdir, f"{b}.refW.gz"), "wb", 1),
            gzip.open(os.path.join(args.outdir, f"{b}.W.gz"), "wb", 1),
        )
    stat = {b: [0, 0, 0, 0, 0] for b in names}   # n_S, bp, n_refW, n_W, n_L
    n_l = n_line = unrouted = 0
    t0 = time.time()

    for line in sys.stdin.buffer:
        n_line += 1
        if not n_line % 20_000_000:
            el = time.time() - t0
            sys.stderr.write(f"[split] {n_line:,} lines, {el:.0f}s "
                             f"({n_line / el / 1e6:.2f}M/s)\n")
            sys.stderr.flush()
        k = line[0:1]
        if k == b"S":
            # S <tab> id <tab> seq <newline>
            j = line.index(b"\t", 2)
            nid = int(line[2:j])
            b = buckets[bisect_right(starts, nid) - 1]
            f = out[b]
            f[0].write(line)
            s = stat[b]
            s[0] += 1
            s[1] += len(line) - j - 2
        elif k == b"L":
            # not written -- adjacencies come back out of the walks -- but
            # counted per chromosome, because ref_adj + novel_adj has to equal
            # this graph's edge count, and the release's graph-stats.tsv
            # describes the per-chromosome graphs rather than the joined GBZ.
            n_l += 1
            j = line.index(b"\t", 2)
            stat[buckets[bisect_right(starts, int(line[2:j])) - 1]][4] += 1
        elif k == b"W" or k == b"P":
            # A GBZ comes out of `vg view -g` with every path as a P line, a
            # .vg with haplotypes as W lines. Route both: only the first node
            # id and the sample name are needed, and both are cheap to reach.
            if k == b"W":
                f = line.split(b"\t", 7)
                m = _FIRST.match(f[6])
                samp = f[1]
            else:
                f = line.split(b"\t", 3)
                m = _LEAD.match(f[2])
                samp = f[1].split(b"#", 1)[0]
            if m is None:
                unrouted += 1
                continue
            nid = int(m.group(1))
            b = buckets[bisect_right(starts, nid) - 1]
            is_ref = samp == ref
            out[b][1 if is_ref else 2].write(line)
            stat[b][2 if is_ref else 3] += 1

    for b in names:
        for fh in out[b]:
            fh.close()
    el = time.time() - t0
    sys.stderr.write(f"[split] {n_line:,} lines in {el:.0f}s; "
                     f"{n_l:,} L lines dropped, {unrouted} unrouted walks\n")
    with open(os.path.join(args.outdir, "split-stats.tsv"), "w") as fh:
        fh.write("#bucket\tnodes\tbp\tref_walks\thap_walks\tedges\n")
        for b in names:
            s = stat[b]
            fh.write(f"{b}\t{s[0]}\t{s[1]}\t{s[2]}\t{s[3]}\t{s[4]}\n")
            sys.stderr.write(f"[split] {b:>8}  {s[0]:>10,} nodes  "
                             f"{s[4]:>11,} edges  {s[1]:>13,} bp  "
                             f"{s[2]:>5} ref  {s[3]:>6} hap\n")
    tot = sum(stat[b][0] for b in names)
    sys.stderr.write(f"[split] total {tot:,} nodes, "
                     f"{sum(stat[b][1] for b in names):,} bp\n")


if __name__ == "__main__":
    main()
