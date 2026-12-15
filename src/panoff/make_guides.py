#!/usr/bin/env python3
"""
Draw a uniform random panel of SpCas9 guides from a reference FASTA.

Uniform over valid sites, not over contigs: every ACGT 20mer followed by an
NGG gets the same chance, which is done in one streaming pass by giving each
candidate a random key and keeping the k smallest (exact sampling without
replacement). A fixed seed makes the panel reproducible.

These are decoys, not designed guides: the point of a panel is to measure how
much of a guide's target set lives outside the reference, and a random panel
gives that without cherry-picking. Real guides drop straight in -- the file is
just 'id<TAB>20mer' per line.
"""
import argparse
import gzip
import sys

import numpy as np

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _CODE[ord(_ch)] = _i
    _CODE[ord(_ch.lower())] = _i
_LET = np.array([b"A", b"C", b"G", b"T", b"N"], dtype="S1")


def iter_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with op(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name = line[1:].strip().split()[0].decode()
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("-k", type=int, default=64)
    ap.add_argument("--seed", type=int, default=20261026)
    ap.add_argument("--guide-len", type=int, default=20)
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--meta", default=None)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    gl = args.guide_len
    win = gl + 3
    keys = np.empty(0)
    picks = []          # (contig, start, seq)
    n_cand = 0

    for name, raw in iter_fasta(args.fasta):
        codes = _CODE[np.frombuffer(raw, dtype=np.uint8)]
        n = codes.size
        if n < win:
            continue
        m = n - win + 1
        # NGG, protospacer all ACGT, and the N of the PAM a real base
        ok = (codes[gl + 1:gl + 1 + m] == 2) & (codes[gl + 2:gl + 2 + m] == 2)
        ok &= codes[gl:gl + m] != 4
        if not ok.any():
            continue
        starts = np.flatnonzero(ok).astype(np.int64)
        # reject any protospacer containing a non-ACGT base
        bad = np.zeros(starts.size, dtype=bool)
        for j in range(gl):
            bad |= codes[starts + j] == 4
        starts = starts[~bad]
        if starts.size == 0:
            continue
        n_cand += starts.size
        k = rng.random(starts.size)
        take = np.argsort(k)[:args.k]
        for i in take:
            s = int(starts[i])
            seq = b"".join(_LET[codes[s:s + gl]]).decode()
            picks.append((float(k[i]), name, s, seq))
        keys = np.array([p[0] for p in picks])
        if picks:
            order = np.argsort(keys)[:args.k]
            picks = [picks[i] for i in order]

    picks.sort(key=lambda p: (p[1], p[2]))
    with open(args.out, "w") as fh:
        for i, (_, name, s, seq) in enumerate(picks):
            fh.write(f"g{i:03d}\t{seq}\n")
    if args.meta:
        with open(args.meta, "w") as fh:
            fh.write("#guide\tseq\tcontig\tpos\n")
            for i, (_, name, s, seq) in enumerate(picks):
                fh.write(f"g{i:03d}\t{seq}\t{name}\t{s}\n")
    sys.stderr.write(f"[guides] {len(picks)} drawn from {n_cand:,} candidate "
                     f"sites (seed {args.seed})\n")


if __name__ == "__main__":
    main()
