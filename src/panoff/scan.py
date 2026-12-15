#!/usr/bin/env python3
"""
Minimal exact CRISPR off-target scanner: mismatch-only, no bulges.

Deliberately simple so that the SAME semantics run over both sides of the
gref-reduction test. A discrepancy is then attributable to the reduction and
not to a third-party tool's quirks. Bulges are out of scope: they widen the
match window (and so the junction slop needed) but do not change whether a
reduction preserves windows, which is what is under test here.

Reports, for every guide, every window whose PAM matches and whose protospacer
is within `--max-mm` substitutions of the guide, on both strands.

Output TSV: guide_id, contig, start(0-based, fwd), strand, matched_window, mismatches
Coordinates are always forward-strand on the input contig; `strand` says which
strand the protospacer+PAM was read from.

A base other than A, C, G or T, in either case, such as the N of an assembly
gap, costs one mismatch in the protospacer and fails every PAM position,
including the PAM's wildcard N. So a reported mismatch count is an upper bound.
If a window holds k such bases in its protospacer, replacing them with real
bases gives between count - k and count mismatches. Such a base can also hide
a site, by pushing its window over `--max-mm` or failing its PAM. We never let
one match, so the scan can hide a site but never invents one. Letting N match
anything instead would make every window of an N run a perfect match for every
guide. The matched window shows each such base as N.
"""
import argparse
import contextlib
import gzip
import hashlib
import os
import sys

import numpy as np

# 0..3 = ACGT, 4 = anything else (N etc). Guide and PAM codes are always 0..3,
# so an N always counts as a mismatch and never satisfies a PAM constraint.
_CODE = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    _CODE[ord(ch)] = i
    _CODE[ord(ch.lower())] = i

_IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def encode(seq_bytes):
    return _CODE[np.frombuffer(seq_bytes, dtype=np.uint8)]


def revcomp_codes(codes):
    """Reverse-complement an encoded array. 0<->3, 1<->2, 4 stays 4."""
    out = codes[::-1].copy()
    comp = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
    return comp[out]


def _open_fasta(path):
    """'-' reads stdin, so a huge FASTA can be piped straight from vg paths
    without ever landing on disk."""
    if path == "-":
        return contextlib.nullcontext(sys.stdin.buffer)
    op = gzip.open if path.endswith(".gz") else open
    return op(path, "rb")


def iter_fasta(path):
    """Yield (name, bytes) per record, streaming to keep memory bounded."""
    name = None
    chunks = []
    with _open_fasta(path) as fh:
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


def blocks(path, pack, sep=b"N" * 22):
    """
    Yield (name, sequence, index) blocks to scan.

    With --pack, many records are concatenated into one buffer so the numpy
    work happens once per 32 Mbp instead of once per record: the edge-context
    layer is ~104 M records of 44 bp genome-wide, and per-record overhead alone
    would take hours. `index` maps a position in the buffer back to its record.

    The N separator stops a PAM from being read across a join, so few windows
    pass the scan across one. It does not stop them all. Each separator N
    costs only one mismatch, so a window can hold up to --max-mm of them and
    still pass. The caller must therefore keep only the windows that lie
    inside one record, and that check is what makes a packed scan report the
    same hits as an unpacked one. On the plus strand such a window starts in
    the last --max-mm bases of a separator and runs into the next record. On
    the minus strand it starts inside a record, and its forward-strand end
    lies in the first --max-mm bases of the separator that follows.
    """
    if not pack:
        for name, raw in iter_fasta(path):
            yield name, raw, None
        return
    buf, names, offs, lens = [], [], [], []
    tot = 0
    for name, raw in iter_fasta(path):
        if tot and tot + len(raw) > pack:
            yield None, sep.join(buf), (np.array(offs), names, np.array(lens))
            buf, names, offs, lens, tot = [], [], [], [], 0
        offs.append(tot)
        names.append(name)
        lens.append(len(raw))
        buf.append(raw)
        tot += len(raw) + len(sep)
    if buf:
        yield None, sep.join(buf), (np.array(offs), names, np.array(lens))


def pam_candidates(codes, guide_len, pam, chunk=8_000_000):
    """Start indices of windows whose PAM matches. PAM is 3' of the protospacer.

    The starts are tested in chunks of `chunk` positions, so the working set
    is three bytes per position of a chunk rather than of the whole block. A
    block can be one long record - a reference path of a whole chromosome is
    one gref fragment - and `--pack` does not bound that.
    """
    n = codes.size
    win = guide_len + len(pam)
    if n < win:
        return np.empty(0, dtype=np.int64)
    # Valid window starts are 0 .. n-win inclusive.
    total = n - win + 1
    size = min(chunk, total)
    # Reused for every chunk and every PAM base: the starts still in the
    # running, the bases allowed at this PAM base, and one allowed base.
    ok = np.empty(size, dtype=bool)
    hit = np.empty(size, dtype=bool)
    one = np.empty(size, dtype=bool)
    found = []
    for lo in range(0, total, chunk):
        m = min(chunk, total - lo)
        o, h, u = ok[:m], hit[:m], one[:m]
        o[:] = True
        for j, ch in enumerate(pam):
            allowed = _IUPAC[ch.upper()]
            at = lo + guide_len + j
            col = codes[at: at + m]
            if allowed == "ACGT":
                # Still must not be N: an ambiguous base is not a real PAM match.
                np.not_equal(col, 4, out=h)
            else:
                np.equal(col, _CODE[ord(allowed[0])], out=h)
                for a in allowed[1:]:
                    np.equal(col, _CODE[ord(a)], out=u)
                    h |= u
            o &= h
        starts = np.flatnonzero(o)
        if starts.size:
            found.append(starts.astype(np.int64) + lo)
    if not found:
        return np.empty(0, dtype=np.int64)
    return found[0] if len(found) == 1 else np.concatenate(found)


def scan_strand(codes, cands, guides, max_mm, chunk=2_000_000,
                at_once=16_000_000):
    """
    Return list of (guide_idx, start, mismatches) for windows within max_mm.
    guides: (G, guide_len) uint8 array of codes.

    `at_once` is the most (guide, start) pairs to count together, and decides
    which of two forms each chunk takes. Counting every guide at once holds a
    (G, C) count and a (G, C) temporary per position, which is 128 MB each at
    64 guides and a chunk of 2 M. Counting one guide at a time holds C bytes,
    but costs a numpy call per guide and position, and that dominates when C
    is small: a layer of 44 bp records gives two candidate starts per record,
    where the per-call cost is all of the cost. Both forms return a chunk's
    hits in the same order, by guide and then by start.
    """
    hits = []
    g_count, g_len = guides.shape
    for lo in range(0, cands.size, chunk):
        sub = cands[lo: lo + chunk]
        if sub.size == 0:
            continue
        if g_count * sub.size <= at_once:
            mm = np.zeros((g_count, sub.size), dtype=np.uint8)
            for j in range(g_len):
                col = codes[sub + j]  # (C,)
                mm += (col[None, :] != guides[:, j][:, None]).view(np.uint8)
            gi, ci = np.nonzero(mm <= max_mm)
            if gi.size:
                hits.append((gi, sub[ci], mm[gi, ci]))
            continue
        # Gather each position's bases once, then take one guide at a time.
        cols = [codes[sub + j] for j in range(g_len)]
        gis, cis, mms = [], [], []
        for g in range(g_count):
            mm = (cols[0] != guides[g, 0]).view(np.uint8)
            for j in range(1, g_len):
                mm += (cols[j] != guides[g, j]).view(np.uint8)
            ci = np.flatnonzero(mm <= max_mm)
            if ci.size:
                gis.append(np.full(ci.size, g, dtype=np.int64))
                cis.append(ci)
                mms.append(mm[ci])
        if gis:
            ci = np.concatenate(cis)
            hits.append((np.concatenate(gis), sub[ci], np.concatenate(mms)))
    return hits


def window_strings(codes, starts, win):
    """Decode the `win`-length windows beginning at `starts`."""
    if starts.size == 0:
        return []
    idx = starts[:, None] + np.arange(win)[None, :]
    letters = np.array([b"A", b"C", b"G", b"T", b"N"], dtype="S1")
    block = letters[codes[idx]]
    return [b"".join(row).decode() for row in block]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--guides", required=True,
                    help="TSV/plain file: 'id<TAB>seq' or bare 'seq' per line")
    ap.add_argument("--pam", default="NGG")
    ap.add_argument("--max-mm", type=int, default=4)
    ap.add_argument("-o", "--out", default="-")
    ap.add_argument("--pack", type=int, default=0, metavar="BP",
                    help="concatenate records into buffers of about BP bases "
                         "before scanning; needed for layers made of tens of "
                         "millions of short records (try 32000000)")
    ap.add_argument("--label", default=None,
                    help="name for this shard, recorded in the output header")
    ap.add_argument("--expect-bp", type=int, default=0,
                    help="fail if the input is not exactly this many bases. "
                         "Use it when the input is a pipe: a producer that "
                         "dies mid-stream otherwise looks like a clean EOF "
                         "and yields a silently partial result.")
    ap.add_argument("--distinct", action="store_true",
                    help="emit the distinct (guide, window) target set with "
                         "its best mismatch count and occurrence count, "
                         "instead of one row per hit. Positions are dropped. "
                         "This is what a ground-truth shard wants: a whole "
                         "haplotype collapses from ~6.4 M rows to ~300 K, and "
                         "the comparison key is (guide, window) anyway.")
    args = ap.parse_args()

    ids, seqs = [], []
    with open(args.guides) as fh:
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
    if not seqs:
        sys.exit("no guides")
    g_len = len(seqs[0])
    if any(len(s) != g_len for s in seqs):
        sys.exit("all guides must be the same length")
    guides = np.stack([encode(s.encode()) for s in seqs])
    if (guides == 4).any():
        sys.exit("guides must contain only ACGT")
    # digest of the panel as scanned, so two shards can never be merged under
    # the illusion that they used the same guides
    guides_sha = hashlib.sha256(
        "\n".join(f"{i}\t{s}" for i, s in zip(ids, seqs)).encode()
    ).hexdigest()[:16]

    win = g_len + len(args.pam)
    # Write a file under a .part name and rename it once the scan has read
    # everything it was promised. A hit table is one shard of a larger
    # answer and a reader cannot tell a truncated one from a complete one,
    # so a run that does not finish must leave no table at all.
    part = None if args.out == "-" else args.out + ".part"
    out = sys.stdout if args.out == "-" else open(part, "w")
    dist = {} if args.distinct else None
    if dist is None:
        out.write("#guide\tcontig\tstart\tstrand\twindow\tmismatches\n")

    done = False
    try:
        n_rec = 0
        n_hit = 0
        n_straddle = 0
        n_bp = 0

        def emit(gidx, contig, pos, strand, wstr, mm):
            nonlocal n_hit
            n_hit += 1
            if dist is None:
                out.write(f"{ids[gidx]}\t{contig}\t{pos}\t{strand}\t{wstr}\t{mm}\n")
                return
            k = (gidx, wstr)
            e = dist.get(k)
            if e is None:
                dist[k] = [mm, 1]
            else:
                e[1] += 1
                if mm < e[0]:
                    e[0] = mm
        for name, raw, index in blocks(args.fasta, args.pack):
            codes = encode(raw)
            # The bases are in `codes` now, and a buffer here can be a whole
            # chromosome, so do not hold the bytes as well.
            del raw
            n = codes.size
            n_rec += 1 if index is None else len(index[1])
            # packed blocks carry 22 bp of N separator between records
            n_bp += n if index is None else int(index[2].sum())
            for strand in ("+", "-"):
                c = codes if strand == "+" else revcomp_codes(codes)
                cands = pam_candidates(c, g_len, args.pam)
                for gi, starts, mms in scan_strand(c, cands, guides, args.max_mm):
                    strs = window_strings(c, starts, win)
                    if strand == "+":
                        fwd = starts
                    else:
                        # a window at `p` on the revcomp of a length-n contig covers
                        # forward interval [n-p-win, n-p)
                        fwd = n - starts - win
                    if index is None:
                        for k in range(gi.size):
                            emit(gi[k], name, fwd[k], strand, strs[k],
                                 int(mms[k]))
                        continue
                    offs, names, lens = index
                    # Keep only windows that lie inside one record. Each window
                    # dropped holds 1 to --max-mm separator N. It passed the scan
                    # because an N costs one mismatch. `idx` is the last record
                    # that starts at or before the window, so a window that starts
                    # in a separator fails the test too.
                    idx = np.searchsorted(offs, fwd, side="right") - 1
                    inside = (fwd + win) <= (offs[idx] + lens[idx])
                    n_straddle += int((~inside).sum())
                    for k in np.flatnonzero(inside):
                        j = idx[k]
                        emit(gi[k], names[j], fwd[k] - offs[j], strand, strs[k],
                             int(mms[k]))

        if dist is not None:
            # self-describing shard: collation refuses to merge shards that
            # disagree on the panel or the scan parameters
            out.write(f"#label\t{args.label or args.fasta}\n"
                      f"#source\t{args.fasta}\n"
                      f"#guides_sha256\t{guides_sha}\n"
                      f"#guides_n\t{len(ids)}\n"
                      f"#pam\t{args.pam}\n"
                      f"#max_mm\t{args.max_mm}\n"
                      f"#records\t{n_rec}\n"
                      f"#bp\t{n_bp}\n"
                      f"#hits\t{n_hit}\n"
                      f"#distinct\t{len(dist)}\n")
            out.write("#guide\twindow\tmismatches\toccurrences\n")
            for (gidx, wstr), (mm, c) in sorted(
                    dist.items(), key=lambda kv: (ids[kv[0][0]], kv[0][1])):
                out.write(f"{ids[gidx]}\t{wstr}\t{mm}\t{c}\n")
        if args.expect_bp and n_bp != args.expect_bp:
            sys.exit(f"[scan] FATAL: read {n_bp} bp, expected {args.expect_bp} "
                     f"({args.expect_bp - n_bp:+d}); input was truncated. "
                     f"No hit table was written.")
        done = True
    finally:
        if out is not sys.stdout:
            out.close()
        # Anything that stops the scan, a FATAL included, leaves no file.
        if part and not done and os.path.exists(part):
            os.remove(part)
    if part:
        os.replace(part, args.out)
    sys.stderr.write(f"[scan] {args.fasta}: {n_rec} records, {n_hit} hits"
                     + (f", {len(dist)} distinct targets" if dist is not None
                        else "")
                     + f" (pam={args.pam}, max_mm={args.max_mm}, "
                       f"guides={len(ids)})"
                     + f", {n_bp:,} bp"
                     + (f", {n_straddle} straddling a pack join dropped\n"
                        if args.pack else "\n"))


if __name__ == "__main__":
    main()
