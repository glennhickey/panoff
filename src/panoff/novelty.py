#!/usr/bin/env python3
"""
Which off-targets does the pangenome have that the reference does not?

Takes a reference-layer hit table and the non-reference layers' hit tables and
reports the targets that exist only in the latter: the set a reference-only
scan cannot see at all. Keyed on (guide, window) like the recall comparison,
because position is not comparable across layers and "does this target exist
in this population" is the question being asked.

Each non-reference hit carries the nearest GRCh38 anchor in its FASTA header,
so the report says where in the reference each pangenome-only target sits.
"""
import argparse
from collections import Counter, defaultdict


def parse_anchor(contig):
    """The 'GRCh38#0#chr1:12345' field of a run/edge header, or None."""
    for f in contig.split("|"):
        if ":" in f and "#" in f:
            return f
    return None


def load(path, want_anchor=False):
    hits = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            key = (f[0], f[4])
            mm = int(f[5])
            prev = hits.get(key)
            # keep the best (fewest mismatches) and an anchor for it
            if prev is None or mm < prev[0]:
                hits[key] = (mm, parse_anchor(f[1]) if want_anchor else f[1])
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--layer", action="append", required=True)
    ap.add_argument("--out", default=None, help="TSV of pangenome-only targets")
    args = ap.parse_args()

    ref = load(args.ref)
    graph = {}
    for p in args.layer:
        for k, v in load(p, want_anchor=True).items():
            if k not in graph or v[0] < graph[k][0]:
                graph[k] = v

    only = {k: v for k, v in graph.items() if k not in ref}
    both = len(set(graph) & set(ref))

    print(f"reference-layer targets      {len(ref):,}")
    print(f"non-reference-layer targets  {len(graph):,} "
          f"({both:,} also in the reference)")
    print(f"PANGENOME-ONLY targets       {len(only):,}")
    print()
    by_mm = Counter(v[0] for v in only.values())
    ref_mm = Counter(v[0] for v in ref.values())
    print(f"{'mismatches':>10} {'reference':>12} {'pangenome-only':>16} "
          f"{'% added':>9}")
    print("-" * 51)
    for m in sorted(set(by_mm) | set(ref_mm)):
        r, o = ref_mm.get(m, 0), by_mm.get(m, 0)
        pct = f"{100 * o / r:8.2f}%" if r else f"{'-':>9}"
        print(f"{m:>10} {r:>12,} {o:>16,} {pct}")
    print()

    per = defaultdict(int)
    for (g, _w), v in only.items():
        per[g] += 1
    hot = sorted(per.items(), key=lambda kv: -kv[1])
    print(f"guides with at least one pangenome-only target: "
          f"{len(per)}/{len({g for g, _ in ref} | {g for g, _ in graph})}")
    print("  most affected: "
          + ", ".join(f"{g}:{n}" for g, n in hot[:10]))

    chrom = Counter()
    for v in only.values():
        a = v[1]
        chrom[a.rsplit(":", 1)[0].rsplit("#", 1)[-1] if a else "unanchored"] += 1
    print("\npangenome-only targets by reference chromosome of the anchor:")
    for c, n in sorted(chrom.items(), key=lambda kv: -kv[1])[:12]:
        print(f"  {c:<12} {n:>7,}")

    if args.out:
        with open(args.out, "w") as fh:
            fh.write("#guide\twindow\tmismatches\tgrch38_anchor\n")
            for (g, w), (mm, a) in sorted(only.items(),
                                          key=lambda kv: (kv[1][0], kv[0])):
                fh.write(f"{g}\t{w}\t{mm}\t{a or '.'}\n")
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
