#!/usr/bin/env python3
"""
Test A comparator: how much of the pangenome's target set each layer stack
holds.

Ground truth is every path materialised FROM THE SAME GRAPH, so a discrepancy
is attributable to the linear reduction and not to graph construction
(construction loss is Test B, measured separately). The comparison key is
(guide, matched window): positions live in incomparable coordinate spaces
across the two sides, and "does this target occur anywhere in this population"
is the question a guide designer actually asks.

  compare.py --gt hits.allref.tsv --gt hits.haps.tsv \
              --layer "1. reference only:hits.ref.tsv:50818468" \
              --layer "2. + node ctx:hits.ref.tsv,hits.ctx.tsv:50818468,21510964"

Each --layer is  label:file[,file...][:bp[,bp...]]  and is CUMULATIVE: the
files listed are unioned. bp is only used for the reduction-factor column.
"""
import argparse
from collections import defaultdict


def load(path):
    s = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            s.add((f[0], f[4]))
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", action="append", required=True)
    ap.add_argument("--gt-bp", type=int, default=0)
    ap.add_argument("--layer", action="append", required=True)
    ap.add_argument("--residual-out", default=None)
    args = ap.parse_args()

    gt = set()
    for p in args.gt:
        gt |= load(p)
    gtn = len(gt)
    gt_per = defaultdict(set)
    for g, w in gt:
        gt_per[g].add(w)
    print(f"ground truth: {gtn:,} distinct (guide, window) targets"
          + (f" from {args.gt_bp:,} bp" if args.gt_bp else ""))
    print()

    hdr = (f"{'layer':<34} {'scanned bp':>12} {'vs GT':>7} {'found':>8} "
           f"{'missed':>7} {'recall':>9} {'extra':>6}")
    print(hdr)
    print("-" * len(hdr))

    last = None
    for spec in args.layer:
        parts = spec.split(":")
        label, files = parts[0], parts[1].split(",")
        bp = sum(int(x) for x in parts[2].split(",")) if len(parts) > 2 else 0
        s = set()
        for f in files:
            s |= load(f)
        found = len(gt & s)
        missed = gtn - found
        fac = f"{args.gt_bp / bp:>6.1f}x" if (bp and args.gt_bp) else f"{'-':>7}"
        print(f"{label:<34} {bp:>12,} {fac} {found:>8,} {missed:>7,} "
              f"{100 * found / gtn:>8.3f}% {len(s - gt):>6}")
        last = s

    miss = gt - last
    print(f"\nresidual after final layer: {len(miss):,} targets")
    per = {g: len(gt_per[g] - {w for gg, w in last if gg == g}) for g in gt_per}
    print(f"guides with 100% recall: {sum(1 for g in per if per[g] == 0)}/{len(per)}")
    if miss:
        worst = sorted(((n, g) for g, n in per.items() if n), reverse=True)
        print("  misses by guide: "
              + ", ".join(f"{g}:{n}" for n, g in worst[:12]))
    if args.residual_out:
        with open(args.residual_out, "w") as fh:
            fh.write("#guide\twindow\n")
            for g, w in sorted(miss):
                fh.write(f"{g}\t{w}\n")
        print(f"  wrote {args.residual_out}")


if __name__ == "__main__":
    main()
