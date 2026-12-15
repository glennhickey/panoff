#!/usr/bin/env python3
"""
Three levels of "the pangenome has an off-target the reference does not".

`novelty.py` keys on (guide, 23 bp window), which answers "does this sequence
exist in this population". That is the right question for sequence novelty but
it over-counts what a guide designer would act on, in two separate ways:

  * the PAM's first base is a wildcard (NGG), so a window differing from a
    reference window only at that base is the same recognition sequence; and
  * a window is a sequence, not a place -- a sequence GRCh38 already carries
    somewhere can still turn up at a locus GRCh38 does not flag.

So this reports, for the pangenome-only windows:

  L1  new window           what novelty.py counts
  L2  new recognition core protospacer+GG absent from GRCh38 entirely
  L3  new locus            no reference hit at least as good within --tol bp
                           of the window's GRCh38 anchor

L3 is the operational number: if a reference-only screen already flags that
locus at equal or better mismatch, the pangenome variant there changes no
decision. If it does not, the screen misses the site.

The anchor is the nearest reference position of the junction the context was
cut at, so L3 is approximate by construction -- hence --tol, and hence the
sensitivity sweep printed at the end.
"""
import argparse
import glob
from collections import Counter, defaultdict

import numpy as np


def core(w):
    """Drop the PAM's wildcard N: protospacer + GG."""
    return w[:20] + w[21:]


def parse_anchor(contig):
    """'...|GRCh38#0#chr1:12345|...' -> ('chr1', 12345), or None."""
    for f in contig.split("|"):
        if ":" in f and "#" in f:
            name, _, pos = f.rpartition(":")
            if pos.isdigit():
                return name.rsplit("#", 1)[-1], int(pos)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--layer", action="append", required=True)
    ap.add_argument("--tol", type=int, default=500,
                    help="bp around the anchor that counts as the same locus")
    ap.add_argument("--guides", default=None,
                    help="restrict to the guide ids in this panel file")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    keep = None
    if args.guides:
        keep = {l.split()[0] for l in open(args.guides) if l.strip()}

    # --- reference side -------------------------------------------------
    ref_win = {}                       # (guide, window) -> best mm
    ref_core = {}                      # (guide, core)   -> best mm
    pos_acc = defaultdict(list)        # (guide, chrom)  -> [(pos, mm)]
    for line in open(args.ref):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        g, chrom, pos, win, mm = f[0], f[1], int(f[2]), f[4], int(f[5])
        if keep is not None and g not in keep:
            continue
        k = (g, win)
        if k not in ref_win or mm < ref_win[k]:
            ref_win[k] = mm
        c = (g, core(win))
        if c not in ref_core or mm < ref_core[c]:
            ref_core[c] = mm
        pos_acc[(g, chrom.rsplit("#", 1)[-1])].append((pos, mm))

    # per (guide, chrom): positions sorted, and a running min-mismatch so a
    # range query is two searchsorted calls and one min over a slice
    index = {}
    for k, v in pos_acc.items():
        v.sort()
        index[k] = (np.fromiter((p for p, _ in v), dtype=np.int64, count=len(v)),
                    np.fromiter((m for _, m in v), dtype=np.int8, count=len(v)))
    del pos_acc

    # --- pangenome side -------------------------------------------------
    graph = {}                         # (guide, window) -> (mm, anchor)
    for p in args.layer:
        for line in open(p):
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            g, mm = f[0], int(f[5])
            if keep is not None and g not in keep:
                continue
            k = (g, f[4])
            if k not in graph or mm < graph[k][0]:
                graph[k] = (mm, parse_anchor(f[1]))
    only = {k: v for k, v in graph.items() if k not in ref_win}

    def best_near(g, anchor, tol):
        """Lowest reference mismatch within tol bp of anchor, or None."""
        if anchor is None:
            return None
        ent = index.get((g, anchor[0]))
        if ent is None:
            return None
        ps, ms = ent
        lo = np.searchsorted(ps, anchor[1] - tol, side="left")
        hi = np.searchsorted(ps, anchor[1] + tol, side="right")
        return None if lo == hi else int(ms[lo:hi].min())

    rows = []
    cls = Counter()
    by_mm = defaultdict(Counter)
    for (g, w), (mm, anchor) in only.items():
        new_core = ref_core.get((g, core(w))) is None
        near = best_near(g, anchor, args.tol)
        new_locus = near is None or near > mm
        lvl = ("L3" if new_locus and new_core else
               "L3-known-seq" if new_locus else
               "L2" if new_core else "L1")
        cls[lvl] += 1
        by_mm[mm][lvl] += 1
        rows.append((g, w, mm, anchor, new_core, new_locus))

    n = len(only)
    nl2 = cls["L2"] + cls["L3"]
    nl3 = cls["L3"] + cls["L3-known-seq"]
    print(f"reference-layer windows      {len(ref_win):,}")
    print(f"pangenome-only windows (L1)  {n:,}"
          f"   {100 * n / len(ref_win):.1f}% of the reference count")
    print(f"  new recognition core (L2)  {nl2:,}   "
          f"({100 * nl2 / n:.1f}% of L1)")
    print(f"  new locus (L3, +-{args.tol} bp)   {nl3:,}   "
          f"({100 * nl3 / n:.1f}% of L1)")
    print(f"    both new seq and locus   {cls['L3']:,}")
    print()
    hdr = (f"{'mm':>3} {'L1 new window':>14} {'L2 new core':>12} "
           f"{'L3 new locus':>13} {'L2 and L3':>10}")
    print(hdr)
    print("-" * len(hdr))
    for m in sorted(by_mm):
        d = by_mm[m]
        print(f"{m:>3} {sum(d.values()):>14,} "
              f"{d['L2'] + d['L3']:>12,} "
              f"{d['L3'] + d['L3-known-seq']:>13,} {d['L3']:>10,}")
    print()
    print("locus tolerance sensitivity (L3 count):")
    for tol in (0, 50, 200, 500, 2000, 10000):
        c = sum(1 for g, w, mm, a, _nc, _nl in rows
                if (lambda b: b is None or b > mm)(best_near(g, a, tol)))
        print(f"  +-{tol:>6} bp   {c:>8,}")

    if args.out:
        with open(args.out, "w") as fh:
            fh.write("#guide\twindow\tmismatches\tanchor\tnew_core\tnew_locus\n")
            for g, w, mm, a, nc, nl in sorted(rows, key=lambda r: (r[2], r[0])):
                fh.write(f"{g}\t{w}\t{mm}\t"
                         f"{a[0] + ':' + str(a[1]) if a else '.'}\t"
                         f"{int(nc)}\t{int(nl)}\n")
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
