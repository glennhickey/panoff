#!/usr/bin/env python3
"""
Merge truth shards and report the recall chain.

The chain has two independent links and they must be measured separately:

  stack      -> truth(graph paths)      the REDUCTION   (expect 100.000%)
  truth(graph) -> truth(assemblies)     CONSTRUCTION    (expect < 100%)

A single number comparing the stack against assembly truth is the product of
the two and tells you nothing about which one moved.

Usage:
  # build each truth set from its shards
  collate_truth.py --shards truth_graph/*.gz -o truth.graph.tsv
  collate_truth.py --shards truth_asm/*.gz   -o truth.asm.tsv

  # link 1: the reduction
  collate_truth.py --truth truth.graph.tsv \\
      --stack hits.wg.ref.tsv --stack 'hits_wg/*.tsv'

  # link 2: construction loss, and the containment check
  collate_truth.py --truth truth.asm.tsv --truth-b truth.graph.tsv
"""
import argparse
import glob
import gzip
import sys
from collections import Counter, defaultdict


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_shard(path):
    """-> (meta dict, {(guide, window): (mm, occurrences)})"""
    meta, rows = {}, {}
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                f = line[1:].rstrip("\n").split("\t")
                if len(f) == 2 and f[0] != "guide":
                    meta[f[0]] = f[1]
                continue
            f = line.rstrip("\n").split("\t")
            rows[(f[0], f[1])] = (int(f[2]), int(f[3]))
    return meta, rows


def read_truth(path):
    """A collated truth file: (meta dict, {(guide, window): (mm, carriers)}).

    The meta comes back because the header is what says which panel and which
    engine produced the file, and two truth sets are comparable only if they
    agree on both.
    """
    meta, out = {}, {}
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                f = line[1:].rstrip("\n").split("\t")
                if len(f) == 2 and f[0] != "guide":
                    meta[f[0]] = f[1]
                continue
            f = line.rstrip("\n").split("\t")
            out[(f[0], f[1])] = (int(f[2]), int(f[3]))
    return meta, out


def read_hits(patterns):
    """Stack hit tables (full format) -> (guide, window) -> best mm."""
    out = {}
    for pat in patterns:
        paths = sorted(glob.glob(pat)) or [pat]
        for p in paths:
            with op(p) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    k, mm = (f[0], f[4]), int(f[5])
                    if k not in out or mm < out[k]:
                        out[k] = mm
    return out


def collate(shard_paths, out_path):
    want = None
    truth = {}
    carriers = Counter()
    per_shard = {}
    engine = None
    for p in shard_paths:
        meta, rows = read_shard(p)
        # The engine identifies a shard along with the panel and the
        # parameters. Two engines agree on the windows they both report and
        # differ at the edges of what each one accepts, so a truth set
        # assembled from both has a boundary running through it that no
        # column records.
        key = (meta.get("guides_sha256"), meta.get("pam"), meta.get("max_mm"),
               meta.get("engine", "scan"))
        if want is None:
            want = key
        elif key != want:
            sys.exit(f"FATAL: {p} was scanned with a different panel, "
                     f"parameters or engine: {key} vs {want}. Shards that "
                     f"disagree on any of those must never be merged.")
        engine = key[3]
        label = meta.get("label", p)
        # One array task per label, so a repeated label means two tasks wrote
        # the same shard or a task list names a sample twice. Overwriting the
        # entry would drop a whole haplotype's bases from the accounting and
        # leave the shard count short, with nothing to show it happened.
        if label in per_shard:
            sys.exit(f"FATAL: two shards are labelled '{label}' ({p} is the "
                     f"second). A label names one haplotype or sample, and "
                     f"the bases of a duplicate would go uncounted.")
        per_shard[label] = (int(meta.get("bp", 0)), len(rows))
        for k, (mm, _n) in rows.items():
            carriers[k] += 1
            cur = truth.get(k)
            if cur is None or mm < cur:
                truth[k] = mm
    if want is None:
        sys.exit("no shards")

    with open(out_path, "w") as fh:
        fh.write(f"#guides_sha256\t{want[0]}\n#pam\t{want[1]}\n"
                 f"#max_mm\t{want[2]}\n#engine\t{engine}\n"
                 f"#shards\t{len(per_shard)}\n"
                 f"#bp\t{sum(v[0] for v in per_shard.values())}\n")
        fh.write("#guide\twindow\tmismatches\tcarriers\n")
        for k in sorted(truth, key=lambda k: (k[0], k[1])):
            fh.write(f"{k[0]}\t{k[1]}\t{truth[k]}\t{carriers[k]}\n")

    nbp = sum(v[0] for v in per_shard.values())
    print(f"shards              {len(per_shard)}")
    print(f"sequence scanned    {nbp:,} bp")
    print(f"distinct targets    {len(truth):,}")
    print(f"panel digest        {want[0]}  (pam {want[1]}, max_mm {want[2]}, "
          f"engine {engine})")
    mm = Counter(truth.values())
    print("\nby mismatch: " + "  ".join(f"{m}mm {mm[m]:,}" for m in sorted(mm)))
    print("\ncarrier spectrum (how many shards contain each target):")
    spec = Counter(carriers.values())
    tot = len(truth)
    singles = spec[1]
    print(f"  in exactly 1 shard   {singles:>9,}  ({100*singles/tot:.1f}%)")
    print(f"  in all {len(per_shard):<3} shards     "
          f"{spec[len(per_shard)]:>9,}  "
          f"({100*spec[len(per_shard)]/tot:.1f}%)")
    import statistics as st
    print(f"  median carriers      {st.median(carriers.values()):>9.0f}")
    print(f"\nwrote {out_path}")
    thin = [(lbl, v) for lbl, v in per_shard.items() if v[0] == 0]
    if thin:
        print(f"\nNOTE: {len(thin)} shard(s) reported 0 bp -- they were not "
              f"length-checked. Re-run make_tasks.py with --path-stats to get "
              f"the guard.")


def compare(truth_path, stack_pats, truth_b_path):
    meta, truth = read_truth(truth_path)
    if stack_pats:
        got = read_hits(stack_pats)
        label = "stack"
    else:
        meta_b, tb = read_truth(truth_b_path)
        got = {k: v[0] for k, v in tb.items()}
        label = truth_b_path
        # Both sides describe how they were made, so check they were made the
        # same way before reading a recall off them. Two truth sets built from
        # different panels or engines are not two measurements of one thing.
        for field, nice in (("guides_sha256", "panel"), ("pam", "PAM"),
                            ("max_mm", "mismatch budget"),
                            ("engine", "engine")):
            a, b = meta.get(field), meta_b.get(field)
            if a is not None and b is not None and a != b:
                sys.exit(f"FATAL: the two truth sets disagree on the {nice}: "
                         f"{truth_path} says {a}, {truth_b_path} says {b}. "
                         f"Comparing them would report a difference between "
                         f"the runs as a difference between the genomes.")

    # Nothing in common at all is a wiring fault, not a measurement. The way
    # it happens is a guide id: the two sides key on (guide, window), so a
    # panel read with different default ids on each arm -- `g0` against
    # `g000` -- gives every target a name the other side never uses. Each arm
    # is correct by itself, so the only symptom is a clean 0.000% recall.
    shared = {k[0] for k in truth} & {k[0] for k in got}
    if truth and got and not shared:
        sys.exit(f"FATAL: {truth_path} and {label} name no guide in common "
                 f"({len(truth):,} and {len(got):,} targets). They were not "
                 f"run on the same panel, or one side's ids were defaulted "
                 f"and the other's were not. The recall this would print is "
                 f"0% for every guide and means nothing.")

    found = {k: v for k, v in truth.items() if k in got}
    missed = {k: v for k, v in truth.items() if k not in got}
    extra = {k: v for k, v in got.items() if k not in truth}

    n = len(truth)
    print(f"truth      {truth_path}: {n:,} targets")
    print(f"compared   {label}: {len(got):,} targets")
    print()
    print(f"found      {len(found):,}")
    print(f"missed     {len(missed):,}")
    print(f"RECALL     {100 * len(found) / n:.3f}%")
    print(f"not in truth {len(extra):,}"
          + ("   <- these are windows the compared set claims but no "
             "haplotype has" if extra else ""))
    print()
    tm = Counter(v[0] for v in truth.values())
    mm_ = Counter(v[0] for v in missed.values())
    print(f"{'mm':>3} {'truth':>12} {'missed':>10} {'recall':>9}")
    print("-" * 38)
    for m in sorted(tm):
        r = 100 * (tm[m] - mm_.get(m, 0)) / tm[m]
        print(f"{m:>3} {tm[m]:>12,} {mm_.get(m, 0):>10,} {r:>8.3f}%")

    if missed:
        car = Counter(truth[k][1] for k in missed)
        print("\nmissed targets by carrier count:")
        for c, k in sorted(car.items())[:8]:
            print(f"  carried by {c:>3} shard(s): {k:>8,}")
        print("\nexamples:")
        for k in sorted(missed, key=lambda k: (truth[k][0], k))[:8]:
            print(f"  {k[0]}  {k[1]}  {truth[k][0]}mm  "
                  f"carriers {truth[k][1]}")

    if truth_b_path and not stack_pats:
        esc = {k for k in tb if k not in truth}
        print()
        print("containment check (graph truth should be a SUBSET of assembly "
              "truth, because clipped haplotypes become separate subrange "
              "paths, not concatenations):")
        print(f"  in {truth_b_path} but not in {truth_path}: {len(esc):,}")
        if len(esc) > 0.001 * max(1, len(tb)):
            print("  *** LARGE. The usual cause is a release mismatch -- "
                  "scanning one release's assemblies against another's "
                  "graph -- or a sample set that is not identical on both "
                  "sides. Check that before reading anything else here.")
        else:
            print("  small, as expected")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", nargs="+", default=None)
    ap.add_argument("-o", "--out", default=None)
    ap.add_argument("--truth", default=None)
    ap.add_argument("--stack", action="append", default=[])
    ap.add_argument("--truth-b", default=None)
    args = ap.parse_args()

    if args.shards:
        if not args.out:
            sys.exit("--shards needs -o")
        paths = []
        for s in args.shards:
            paths.extend(sorted(glob.glob(s)) or [s])
        collate(paths, args.out)
        return
    if args.truth and (args.stack or args.truth_b):
        compare(args.truth, args.stack, args.truth_b)
        return
    sys.exit("give --shards/-o to build a truth set, or --truth with "
             "--stack/--truth-b to compare")


if __name__ == "__main__":
    main()
