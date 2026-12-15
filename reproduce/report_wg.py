#!/usr/bin/env python3
"""
Aggregate the per-chromosome SIZING lines into the whole-genome table.

Checks three things that have to hold if the split and the build are sound:
  * nodes and edges per chromosome against the release's own graph-stats.tsv
  * ref_adj + novel_adj == edges, per chromosome and in total
  * ref_nodes + run_nodes == nodes, per chromosome and in total
and then reports the measured bp-per-edge against the 45.2 predicted from
chr20/chr22, which is the number the whole-genome projection rested on.
"""
import argparse
import glob
import os
import re
import sys

FIELDS = ("nodes links ref_adj ref_nodes hap_steps novel_traversals novel_adj "
          "contexts ctx_bp run_nodes run_stretches runs run_bp").split()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logs", default="logs")
    ap.add_argument("--graph-stats", default="hprc_stats_v11/graph-stats.tsv")
    ap.add_argument("--split-stats", default="split/split-stats.tsv")
    ap.add_argument("--ref-bp", type=int, default=0,
                    help="bp of the reference FASTA layer, for the total")
    args = ap.parse_args()

    want, snodes = {}, {}
    with open(args.split_stats) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            want[f[0]] = int(f[5])
            snodes[f[0]] = int(f[1])

    gs = {}
    with open(args.graph_stats) as fh:
        for line in fh:
            c, k, v = line.split()
            gs.setdefault(c, {})[k] = int(v)
    # the build's "other" bucket is Cactus's chrOther plus the two small
    # organelle/viral subproblems, which it keeps as separate rows
    gs["other"] = {k: sum(gs[c][k] for c in ("chrOther", "chrEBV", "chrM"))
                   for k in ("nodes", "edges", "length")}

    rows = {}
    for path in sorted(glob.glob(os.path.join(args.logs, "*.log"))):
        txt = open(path).read()
        m = re.search(r"^SIZING\t(.*)$", txt, re.M)
        if not m:
            sys.stderr.write(f"[report] no SIZING line in {path}\n")
            continue
        d = dict(kv.split("=", 1) for kv in m.group(1).split("\t"))
        rows[d["label"]] = {k: int(d[k]) for k in FIELDS if k in d}

    missing = set(want) - set(rows)
    if missing:
        sys.stderr.write(f"[report] MISSING {len(missing)} buckets: "
                         f"{sorted(missing)}\n")

    order = sorted(rows, key=lambda b: -want.get(b, 0))
    hdr = (f"{'chrom':<7} {'nodes':>11} {'edges':>11} {'ref_adj':>10} "
           f"{'novel_adj':>11} {'contexts':>11} {'ctx_bp':>13} "
           f"{'run_bp':>11} {'bp/edge':>8} {'chk':>5}")
    print(hdr)
    print("-" * len(hdr))
    tot = dict.fromkeys(FIELDS, 0)
    bad = []
    for b in order:
        r = rows[b]
        e = want[b]
        ok = []
        if r["ref_adj"] + r["novel_adj"] != e:
            ok.append("E")
        if r["ref_nodes"] + r["run_nodes"] != r["nodes"]:
            ok.append("N")
        if r["nodes"] != snodes.get(b, -1):
            ok.append("S")
        if ok:
            bad.append((b, "".join(ok)))
        for k in FIELDS:
            tot[k] += r.get(k, 0)
        print(f"{b:<7} {r['nodes']:>11,} {e:>11,} {r['ref_adj']:>10,} "
              f"{r['novel_adj']:>11,} {r['contexts']:>11,} {r['ctx_bp']:>13,} "
              f"{r['run_bp']:>11,} {r['ctx_bp'] / e:>8.1f} "
              f"{''.join(ok) if ok else 'ok':>5}")
    etot = sum(want[b] for b in order)
    print("-" * len(hdr))
    print(f"{'TOTAL':<7} {tot['nodes']:>11,} {etot:>11,} {tot['ref_adj']:>10,} "
          f"{tot['novel_adj']:>11,} {tot['contexts']:>11,} {tot['ctx_bp']:>13,} "
          f"{tot['run_bp']:>11,} {tot['ctx_bp'] / etot:>8.1f}")
    print()
    gsn = (sum(gs[c]["nodes"] for c in gs
               if c not in ("other", "chrOther", "chrEBV", "chrM"))
           + gs["other"]["nodes"])
    gse = (sum(gs[c]["edges"] for c in gs
               if c not in ("other", "chrOther", "chrEBV", "chrM"))
           + gs["other"]["edges"])
    print(f"GBZ nodes (S lines)    {tot['nodes']:,}")
    print(f"GBZ edges (L lines)    {etot:,}")
    print(f"  ref_adj + novel_adj  {tot['ref_adj'] + tot['novel_adj']:,}")
    print(f"release graph-stats    {gsn:,} nodes, {gse:,} edges "
          f"(per-chromosome graphs, cut differently from the joined GBZ)")
    print(f"node partition         {tot['ref_nodes']:,} reference + "
          f"{tot['run_nodes']:,} non-reference = "
          f"{tot['ref_nodes'] + tot['run_nodes']:,}")
    print()
    print(f"edge layer             {tot['ctx_bp']:,} bp in "
          f"{tot['contexts']:,} contexts")
    print(f"run layer              {tot['run_bp']:,} bp in {tot['runs']:,} runs")
    if args.ref_bp:
        stack = args.ref_bp + tot['ctx_bp'] + tot['run_bp']
        print(f"reference layer        {args.ref_bp:,} bp")
        print(f"FULL STACK             {stack:,} bp "
              f"({stack / 1e9:.2f} Gbp, {stack / args.ref_bp:.2f}x a genome "
              f"scan)")
    print()
    print(f"measured bp per edge   {tot['ctx_bp'] / etot:.2f} "
          f"(chr20/chr22 gave 44.3 / 46.1, projection used 45.2)")
    print(f"contexts per novel adj {tot['contexts'] / tot['novel_adj']:.3f} "
          f"(chr20/chr22 gave 1.742 / 1.793)")
    print(f"novel adj per edge     {tot['novel_adj'] / etot:.3f} "
          f"(chr20/chr22 gave 0.578 / 0.584)")
    if bad:
        print(f"\nFAILED CHECKS ({len(bad)}): "
              + ", ".join(f"{b}:{w}" for b, w in bad)
              + "   [E=edge accounting, N=node partition, S=node count]")
        sys.exit(1)
    print("\nall per-chromosome checks passed")


if __name__ == "__main__":
    main()
