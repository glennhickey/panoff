#!/usr/bin/env python3
"""
Turn the reference-path GAF into per-chromosome P lines.

A GBZ keeps its reference paths outside the GBWT, and `vg view -g` emits them
after every haplotype, so the split's reference files stay empty until the very
end of a long stream. This writes them straight from `vg paths -A` instead,
which costs a minute and does not depend on where in the GFA they land.

The walk column of the GAF is already in W-line syntax, so each record becomes
  P <name> <id>+,<id>-,... *
routed to the chromosome that owns its first node.
"""
import argparse
import gzip
import os
import re
import sys
from bisect import bisect_right

_TOK = re.compile(rb"([><])(\d+)")


def load_intervals(path):
    """Same routing table as split_gfa.py, inlined because isolated mode
    (-I) drops the script's own directory from sys.path."""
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
                prim.append((mn, bucket))
    if other_lo is not None:
        prim.append((other_lo, "other"))
    prim.sort()
    return [x[0] for x in prim], [x[1] for x in prim]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gaf")
    ap.add_argument("--ranges", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--suffix", default="refW.gz")
    args = ap.parse_args()

    starts, buckets = load_intervals(args.ranges)
    os.makedirs(args.outdir, exist_ok=True)
    out = {}
    stat = {}
    op = gzip.open if args.gaf.endswith(".gz") else open
    with op(args.gaf, "rb") as fh:
        for line in fh:
            if line.startswith(b"@"):
                continue
            f = line.rstrip(b"\n").split(b"\t")
            name, walk = f[0], f[5]
            first = _TOK.match(walk)
            if first is None:
                sys.stderr.write(f"[gaf2p] skipping {name.decode()}: "
                                 f"unparsable walk\n")
                continue
            b = buckets[bisect_right(starts, int(first.group(2))) - 1]
            if b not in out:
                out[b] = gzip.open(
                    os.path.join(args.outdir, f"{b}.{args.suffix}"), "wb", 1)
                stat[b] = [0, 0]
            # ">12<13" -> "12+,13-"
            steps = _TOK.findall(walk)
            body = b",".join(n + (b"+" if d == b">" else b"-")
                             for d, n in steps)
            out[b].write(b"P\t" + name + b"\t" + body + b"\t*\n")
            stat[b][0] += 1
            stat[b][1] += len(steps)
    for b in out:
        out[b].close()
    for b in sorted(stat):
        sys.stderr.write(f"[gaf2p] {b:>8}  {stat[b][0]:>4} path(s)  "
                         f"{stat[b][1]:>12,} steps\n")
    sys.stderr.write(f"[gaf2p] {sum(v[0] for v in stat.values())} paths, "
                     f"{sum(v[1] for v in stat.values()):,} steps, "
                     f"{len(stat)} buckets\n")


if __name__ == "__main__":
    main()
