#!/usr/bin/env python3
"""
Fold a canonical hit table into a distinct-target shard.

engine.py writes one row per hit. collate_truth.py reads shards of distinct
(guide, window) targets. This is the step between them, and it is what lets an
outside engine produce a truth arm at all.

The shard header is scan.py's, field for field, because one parser in
collate_truth.py reads both producers' shards and refuses to merge any that
disagree on the panel or the scan parameters. The panel digest especially has
to be computed scan.py's way, over `id<TAB>spacer` lines of the panel as
scanned; panel_digest says why the id is in there.

Usage:
  shard_from_hits.py HITS.tsv --panel wg.guides.txt --pam NGG --max-mm 4 \\
      --label 'HG00438#1' --engine cas-offinder --bp 3117275501 -o shard.tsv

--bp is how much sequence the engine was given, counted by the caller, and it
is required. collate_truth.py adds it up to report the sequence a truth set
rests on, and treats a shard claiming 0 bp as one nobody length-checked. The
engine arms cannot use scan.py's --expect-bp guard, so the count the caller
passes here is the only record of what was actually read.
"""
import argparse
import gzip
import hashlib
import os
import sys
from collections import Counter

NEEDED = ("guide", "window", "mismatches", "bulges")


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_panel(path):
    """(ids, spacers) from the guide panel, by scan.py's rules.

    A line of two or more fields gives an id and a spacer. A line of one field
    is a bare spacer, and takes `g<n>` for its position in the panel, counting
    from zero.
    """
    ids, seqs = [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                ids.append(parts[0])
                seqs.append(parts[1].upper())
            else:
                ids.append(f"g{len(ids)}")
                seqs.append(parts[0].upper())
    return ids, seqs


def panel_digest(ids, seqs):
    """The panel's identity, as scan.py records it in a shard header.

    The id goes in along with the spacer, so renaming a guide makes a
    different panel. An id is half of the comparison key, and two arms that
    key the same spacer under different ids agree on nothing while appearing
    to have been run on the same guides.
    """
    return hashlib.sha256(
        "\n".join(f"{i}\t{s}" for i, s in zip(ids, seqs)).encode()
    ).hexdigest()[:16]


def read_hits(path, ids, win, max_mm):
    """-> ({(guide, window): [best mm, occurrences]}, rows read)

    Reads engine.py's canonical table. The columns are taken by name from the
    header rather than by position, so a table written by some later version
    that orders them differently is read correctly or refused, never misread.

    Every check here is a claim about the table that the comparison downstream
    depends on, and each one fails the shard rather than recording a target
    that cannot be compared.
    """
    known = set(ids)
    dist = {}
    n_row = 0
    with op(path) as fh:
        head = fh.readline()
        if not head.startswith("#"):
            sys.exit(f"FATAL: {path} has no '#' header line. engine.py writes "
                     f"one naming its columns, and this reads the columns by "
                     f"name.")
        cols = head[1:].rstrip("\n").split("\t")
        at = {name: i for i, name in enumerate(cols)}
        missing = [c for c in NEEDED if c not in at]
        if missing:
            sys.exit(f"FATAL: {path} has no {', '.join(missing)} column. Its "
                     f"columns are {', '.join(cols)}.")
        width = len(cols)
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            n_row += 1
            if len(f) != width:
                sys.exit(f"FATAL: {path} line {n_row + 1} has {len(f)} fields, "
                         f"not {width}. A tab inside a field shifts every "
                         f"column after it.")
            guide, window = f[at["guide"]], f[at["window"]]
            if guide not in known:
                sys.exit(f"FATAL: {path} has hits for guide '{guide}', which "
                         f"is not in the panel. The hits and the shard must "
                         f"come from one panel, or the two sides of the "
                         f"comparison are keyed on different ids and overlap "
                         f"in nothing.")
            # A bulged hit is not a window of the sequence, so (guide, window)
            # does not identify it and the two arms cannot be compared on it.
            # No engine in use reports bulges; one that did would need the key
            # to carry the bulge pattern too.
            if f[at["bulges"]] != "0":
                sys.exit(f"FATAL: {path} line {n_row + 1} reports "
                         f"{f[at['bulges']]} bulges. This shard format keys a "
                         f"target on its window alone, which a bulged "
                         f"alignment has no single one of.")
            if len(window) != win or any(c not in "ACGTN" for c in window):
                sys.exit(f"FATAL: {path} line {n_row + 1} has window "
                         f"'{window}', which is not {win} bases of ACGTN. The "
                         f"adapter in engine.py is what makes an engine's "
                         f"windows comparable, so this is a fault there.")
            mm = int(f[at["mismatches"]])
            if mm > max_mm:
                sys.exit(f"FATAL: {path} line {n_row + 1} has {mm} "
                         f"mismatches, over the --max-mm {max_mm} this shard "
                         f"claims. A shard's header has to describe how it "
                         f"was made.")
            e = dist.get((guide, window))
            if e is None:
                dist[(guide, window)] = [mm, 1]
            else:
                e[1] += 1
                if mm < e[0]:
                    e[0] = mm
    return dist, n_row


def main():
    ap = argparse.ArgumentParser(
        description="Fold engine.py's hit table into a truth shard.")
    ap.add_argument("hits", help="canonical hit table from engine.py")
    ap.add_argument("--panel", required=True, help="the guide panel scanned")
    ap.add_argument("--pam", required=True)
    ap.add_argument("--max-mm", type=int, required=True)
    ap.add_argument("--label", required=True,
                    help="name for this shard; must be unique across the arm")
    ap.add_argument("--engine", required=True,
                    help="the engine that produced the hits, recorded so that "
                         "shards from two engines cannot be merged or "
                         "compared as if one tool had made them")
    ap.add_argument("--bp", type=int, required=True,
                    help="bases the engine was given, counted by the caller")
    ap.add_argument("--source", default=None, help="what was scanned [--label]")
    ap.add_argument("--records", type=int, default=0,
                    help="FASTA records scanned, for the header only")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    ids, seqs = read_panel(args.panel)
    if not seqs:
        sys.exit(f"FATAL: no guides in {args.panel}")
    if len(set(ids)) != len(ids):
        dup = [g for g, n in Counter(ids).items() if n > 1]
        sys.exit(f"FATAL: {args.panel} names {len(dup)} guide(s) twice "
                 f"({', '.join(sorted(dup)[:5])}). An id is half of the "
                 f"comparison key, so two guides cannot share one.")
    g_len = len(seqs[0])
    if any(len(s) != g_len for s in seqs):
        sys.exit(f"FATAL: {args.panel} mixes spacer lengths. A window is one "
                 f"length for the whole panel.")
    if args.bp <= 0:
        sys.exit(f"FATAL: --bp is {args.bp}. Pass the bases the engine read; "
                 f"a shard that claims none is one nobody length-checked.")

    win = g_len + len(args.pam)
    dist, n_row = read_hits(args.hits, ids, win, args.max_mm)

    # Write under a .part name and rename once the whole shard is written, as
    # scan.py does. A shard is one piece of a larger answer, and a reader
    # cannot tell a truncated one from a complete one.
    part = args.out + ".part"
    done = False
    try:
        with open(part, "w") as out:
            out.write(f"#label\t{args.label}\n"
                      f"#source\t{args.source or args.label}\n"
                      f"#engine\t{args.engine}\n"
                      f"#guides_sha256\t{panel_digest(ids, seqs)}\n"
                      f"#guides_n\t{len(ids)}\n"
                      f"#pam\t{args.pam}\n"
                      f"#max_mm\t{args.max_mm}\n"
                      f"#records\t{args.records}\n"
                      f"#bp\t{args.bp}\n"
                      f"#hits\t{n_row}\n"
                      f"#distinct\t{len(dist)}\n")
            out.write("#guide\twindow\tmismatches\toccurrences\n")
            for k in sorted(dist):
                mm, c = dist[k]
                out.write(f"{k[0]}\t{k[1]}\t{mm}\t{c}\n")
        done = True
    finally:
        if not done and os.path.exists(part):
            os.remove(part)
    os.replace(part, args.out)

    sys.stderr.write(f"[shard] {args.label}: {n_row:,} hits -> "
                     f"{len(dist):,} distinct targets, {args.bp:,} bp "
                     f"({args.engine}, pam={args.pam}, max_mm={args.max_mm}, "
                     f"guides={len(ids)})\n")


if __name__ == "__main__":
    main()
