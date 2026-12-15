#!/usr/bin/env python3
"""
Node-id block per reference contig, from the reference walks (vg paths -A).

Minigraph-Cactus joins the per-chromosome graphs with `vg ids -j`, so each
chromosome's component occupies a contiguous id block. Those blocks are what
lets a single pass over the whole-genome GFA be split by chromosome: the
reference walk of a contig pins its block, and any id in the gap above a block
belongs to that same block (the non-reference nodes hanging off it).

Writes: contig, steps, min_id, max_id, bucket. Disjointness is checked here and
re-checked downstream -- layers.py fails if a walk ever references a node that
was routed away from it.
"""
import argparse
import gzip
import re
import sys

_TOK = re.compile(rb"[><]")
_PRIMARY = re.compile(r"^.*#(chr(?:[0-9]+|X|Y))$")


def ids_minmax(path_bytes, chunk=16 << 20):
    """min, max and count of node ids in a walk string, in bounded memory."""
    mn = mx = None
    cnt = 0
    n = len(path_bytes)
    pos = 0
    while pos < n:
        end = min(pos + chunk, n)
        if end < n:
            # don't cut a number in half: extend to the next delimiter
            nxt = [k for k in (path_bytes.find(b">", end),
                               path_bytes.find(b"<", end)) if k != -1]
            end = min(nxt) if nxt else n
        vals = [int(p) for p in _TOK.split(path_bytes[pos:end]) if p]
        if vals:
            cnt += len(vals)
            a, b = min(vals), max(vals)
            mn = a if mn is None else min(mn, a)
            mx = b if mx is None else max(mx, b)
        pos = end
    return mn, mx, cnt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gaf", help="reference-path GAF from vg paths -A (.gz ok)")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    op = gzip.open if args.gaf.endswith(".gz") else open
    rows = []
    with op(args.gaf, "rb") as fh:
        for line in fh:
            if line.startswith(b"@"):
                continue
            f = line.rstrip(b"\n").split(b"\t")
            name = f[0].decode()
            mn, mx, cnt = ids_minmax(f[5])
            if mn is None:
                sys.stderr.write(f"[ranges] WARNING: {name} has an empty walk\n")
                continue
            m = _PRIMARY.match(name)
            rows.append((mn, mx, cnt, name, m.group(1) if m else "other"))

    rows.sort()
    with open(args.out, "w") as out:
        out.write("#contig\tsteps\tmin_id\tmax_id\tbucket\n")
        for mn, mx, cnt, name, bucket in rows:
            out.write(f"{name}\t{cnt}\t{mn}\t{mx}\t{bucket}\n")

    overlaps = 0
    prev = None
    for mn, mx, cnt, name, bucket in rows:
        if prev is not None and mn <= prev[1]:
            overlaps += 1
            if overlaps <= 5:
                sys.stderr.write(
                    f"[ranges] OVERLAP: {name} [{mn},{mx}] vs "
                    f"{prev[3]} [{prev[0]},{prev[1]}]\n")
        prev = (mn, mx, cnt, name)
    buckets = {}
    for mn, mx, cnt, name, bucket in rows:
        b = buckets.setdefault(bucket, [0, 0])
        b[0] += 1
        b[1] += cnt
    sys.stderr.write(f"[ranges] {len(rows)} contigs, {len(buckets)} buckets, "
                     f"{sum(v[1] for v in buckets.values()):,} reference steps, "
                     f"{overlaps} overlapping id blocks\n")
    sys.stderr.write(f"[ranges] id span {rows[0][0]:,}-{rows[-1][1]:,}\n")


if __name__ == "__main__":
    main()
