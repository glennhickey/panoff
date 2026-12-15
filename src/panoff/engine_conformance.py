#!/usr/bin/env python3
"""
Decide whether an engine may be plugged in, by testing it against an oracle.

An engine is interchangeable with another only when it finds the same
windows. Documentation is thin evidence for that, because the conventions
engines differ over are the ones the downstream joins depend on. Positions
may be 0-based or 1-based. A reported position may refer to either strand.
Matched bases may come back as read or always forward. An N may or may not
satisfy a PAM. It may or may not cost a mismatch in the protospacer. The PAM
may or may not be included in the reported sequence.

So this builds a small test genome with windows planted at known places,
works out the whole expected answer by brute force in plain Python, and then
requires the engine, run through engine.py, to reproduce that answer exactly.
The brute-force pass shares no code with the numpy scanner the rest of this
work used, which makes it an independent check on that scanner too.

The expected answer follows panoff's rule for N. A base outside ACGT costs
one mismatch in the protospacer and fails every PAM position, including the
PAM's wildcard N. Planted cases pin the rule down.

With `--engine scan`, the test also runs scan.py with --pack. The
whole-genome scans pass that option (reproduce/scan_wg.sh), and engine.py
never does. Packing joins records into one buffer with N between them. Since
an N costs only a mismatch, a window can start in the N before a record, or
run into the N after one, and still pass. No record spells such a window, so
scan.py has to drop it. The test genome has records that make one on each
strand. The packed result must equal the expected answer, both with the
genome in one buffer and with it split over two.

The planted cases use N, the only base outside ACGT that the covers hold.
scan.py and the oracle here disagree over a lower-case base, which scan.py
reads as the base it spells and the oracle counts as a mismatch, so the test
genome is upper case throughout and leaves that case alone.

Before any engine runs, the test checks its own genome. Every planted case
must have its intended outcome in the expected answer, and a case that holds
N must become a hit once its N are replaced by the bases they stand in for.
The records planted for packing must make a window across a join on each
strand.

    engine_conformance.py --engine scan
    engine_conformance.py --engine external --command '...' --map '...'

Every disagreement is printed, with the planted case at its place if there
is one. A failure here is a question about which convention the engine
follows, and the shape of the disagreement answers it, so the report also
names the two patterns that account for most failures: a constant offset in
`start`, and a flipped strand.
"""
import argparse
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

_RC = str.maketrans("ACGTN", "TGCAN")

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

# The N that scan.py --pack puts between records. They are copied rather than
# imported, because this file deliberately shares no code with the scanner.
PACK_SEPARATOR = "N" * 22

# The --pack size of the whole-genome scans (reproduce/scan_wg.sh). It holds
# the whole test genome in one buffer.
WHOLE_GENOME_PACK = 32_000_000


def revcomp(s):
    return s.translate(_RC)[::-1]


def oracle(records, panel, pam, max_mm):
    """Return every hit, found one window and one base at a time.

    This is the definition the engines are measured against, so it is written
    to be read rather than to be fast.

    A window is a protospacer the length of the guide followed by the PAM. It
    is reported at the forward-strand offset of its leftmost base whichever
    strand it was read from, and its bases are given as read on that strand. A
    base outside ACGT counts as a mismatch and fails every PAM position.
    """
    pam_sets = [set(IUPAC[c]) for c in pam]
    hits = set()
    for name, seq in records:
        for gid, spacer in panel:
            L = len(spacer) + len(pam)
            for i in range(len(seq) - L + 1):
                fwd = seq[i:i + L]
                for strand in ("+", "-"):
                    w = fwd if strand == "+" else revcomp(fwd)
                    if any(w[len(spacer) + j] not in pam_sets[j]
                           for j in range(len(pam))):
                        continue
                    mm = 0
                    for a, b in zip(w[:len(spacer)], spacer):
                        if a != b or a not in "ACGT":
                            mm += 1
                            if mm > max_mm:
                                break
                    if mm <= max_mm:
                        hits.add((gid, name, i, strand, w, mm))
    return hits


def pam_bases(pam, prefer):
    """Return bases that satisfy `pam`, with `prefer` wherever the PAM allows
    it, and the first base the PAM allows elsewhere.

    The test plants these rather than the PAM's own letters. An R in the
    genome is not a base, so a window planted with one would fail its PAM,
    and its case would test nothing. For NGG, this is NGG with `prefer` in
    place of its N.
    """
    return "".join(prefer if prefer in IUPAC[c] else IUPAC[c][0]
                   for c in pam)


def make_genome(panel, pam, max_mm, seed=20251027):
    """Return a test genome with a window planted for each hard case, and the
    cases.

    The planted cases are the ones engines disagree over. A hit on each
    strand. A hit flush against the start of a record and another against the
    end, where an off-by-one shows. A PAM whose wildcard base is not the
    obvious one. A near miss with five mismatches, which must stay out of the
    answer under a smaller budget. An N inside a protospacer. Two records, so
    a per-record offset cannot pass for a genome-wide one.

    A third record holds the N cases, which pin down the rule for N. Each is
    the first guide before a clean PAM, with some bases replaced by N. With
    max_mm N at its PAM-distal end, it is a hit with max_mm mismatches. With
    one more N, it is out of the answer. With an N at a wildcard base of the
    PAM, it is out of the answer, although an engine that lets an N match
    would report it with no mismatches. With an N at a fixed base of the PAM,
    it is out of the answer too. One case has an N in the middle of the
    protospacer, on the minus strand. The record also holds a run of N two
    windows long, where no guide has a hit, and where an engine that lets an
    N match finds every guide on both strands.

    Records four to six test scan.py --pack, which puts N between the records
    it joins. The first opens with the first guide minus its first base, then
    a clean PAM. In a packed buffer, a window that starts on the last N before
    that record passes with one mismatch. The second ends with the reverse
    complement of the same bases. A minus-strand window that runs one base
    into the N after that record passes too, and its start lies inside the
    record. The third is filler. A buffer has N only between records, so the
    second record needs a record after it. No record spells either window, so
    neither is in the expected answer.

    The seventh record ends one base into a minus-strand window of the second
    guide, so an engine that reads on past the end of the last record of a
    file reports a hit that is not in the genome.

    The result is (records, cases, skipped). `records` is a list of (name,
    bases). Each case is a tuple (label, guide id, record, start, strand,
    window, mismatches). It describes a window planted at that forward-strand
    start in that record, as read on that strand. Its mismatches are those of
    the window against the guide, or None when the window fails its PAM. A
    case belongs in the expected answer exactly when its mismatches are
    within max_mm. A case with no guide and no window marks a place where no
    guide may have a hit. `skipped` describes the cases that this PAM or
    budget leaves no room for.
    """
    rnd = random.Random(seed)
    bg = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
    g0, spacer = panel[0]
    g1, other = panel[1]
    pam_ok = pam_bases(pam, "A")
    win = len(spacer) + len(pam)
    records, cases, skipped = [], [], []

    def record(name):
        records.append((name, []))

    def add(bases):
        records[-1][1].append(bases)

    def offset():
        return sum(len(p) for p in records[-1][1])

    def plant(label, gid, window, mm, strand="+"):
        """Append `window` to the current record so that it reads that way
        on `strand`, and add it to the cases."""
        cases.append((label, gid, records[-1][0], offset(), strand, window,
                      mm))
        add(window if strand == "+" else revcomp(window))

    # record 1: forward at offset 0, reverse later, a PAM variant, an N
    record("conf_record_1")
    plant("flush against the start", g0, spacer + pam_ok, 0)
    add(bg(37))
    plant("reverse strand", g1, other + pam_bases(pam, "T"), 0, "-")
    add(bg(41))
    plant("N in the protospacer", g0, spacer[:-1] + "N" + pam_ok, 1)
    add(bg(29))
    plant("another wildcard base", g0, spacer + pam_bases(pam, "C"), 0)
    add(bg(53))

    # record 2: a hit flush against the end, and a deliberate near-miss
    mutate = list(other)
    for k in (2, 7, 11, 15, 18):
        mutate[k] = "ACGT"[("ACGT".index(mutate[k]) + 1) % 4]
    record("conf_record_2")
    add(bg(61))
    plant("near miss, five mismatches", g1, "".join(mutate) + pam_ok, 5)
    add(bg(47))
    plant("flush against the end", g0, spacer + pam_ok, 0)

    # record 3: the N cases. The random bases between them are longer than a
    # window, so no window holds parts of two cases.
    gap = lambda: bg(win + 11)
    record("conf_n_cases")
    add(gap())
    for n in (max_mm, max_mm + 1):
        if n == 0:
            skipped.append("0 N at the PAM-distal end, which is the clean "
                           "hit that record 1 already plants")
            continue
        if n > len(spacer):
            skipped.append(f"{n} N in a {len(spacer)} nt protospacer")
            continue
        plant(f"{n} N at the PAM-distal end", g0,
              "N" * n + spacer[n:] + pam_ok, n)
        add(gap())
    # An engine may apply the rule for N on one strand and not the other, so
    # each PAM case goes in on both strands.
    wildcards = [j for j, c in enumerate(pam) if IUPAC[c] == "ACGT"]
    fixed = [j for j, c in enumerate(pam) if IUPAC[c] != "ACGT"]
    for strand in "+-":
        for j in wildcards:
            plant(f"N at PAM base {j + 1}, a wildcard, {strand} strand", g0,
                  spacer + pam_ok[:j] + "N" + pam_ok[j + 1:], None, strand)
            add(gap())
    if not wildcards:
        skipped.append(f"an N at a wildcard base of the PAM, since {pam} "
                       f"has no wildcard")
    if fixed:
        j = fixed[0]
        for strand in "+-":
            plant(f"N at PAM base {j + 1}, which must be {pam[j]}, {strand} "
                  f"strand", g0,
                  spacer + pam_ok[:j] + "N" + pam_ok[j + 1:], None, strand)
            add(gap())
    else:
        skipped.append(f"an N at a fixed base of the PAM, since {pam} has "
                       f"none")
    # Each window wholly inside the run is a case with no guide. No guide may
    # have a hit there, on either strand.
    start = offset()
    for s in range(start, start + win + 1):
        for strand in "+-":
            cases.append(("inside a run of N", None, records[-1][0], s,
                          strand, None, None))
    add("N" * (2 * win))
    add(gap())
    mid = len(spacer) // 2
    plant("N in the protospacer, minus strand", g0,
          spacer[:mid] + "N" + spacer[mid + 1:] + pam_ok, 1, "-")
    add(gap())

    # records 4 to 6: no hit of their own, but a window on each strand across
    # a join when packed
    record("conf_join_head")
    add(spacer[1:] + pam_ok)
    add(bg(19))
    record("conf_join_tail")
    add(bg(19))
    add(revcomp(spacer[1:] + pam_ok))
    record("conf_join_filler")
    add(bg(29))

    # record 7: the last record ends one base into a minus-strand window. No
    # window fits there, so no engine may report a hit. An engine that reads
    # on past the end of the last record finds the second guide with one
    # mismatch, since the base it takes for the PAM-distal end of the window
    # comes from outside the genome.
    record("conf_short_tail")
    add(gap())
    cases.append(("a window past the end of the last record", None,
                  records[-1][0], offset(), "-", None, None))
    add(revcomp(other + pam_ok)[:-1])

    return ([(name, "".join(parts)) for name, parts in records], cases,
            skipped)


def unmet(cases, want, max_mm):
    """Return the labels of the planted cases whose intended outcome is not in
    the expected answer `want`.

    A case within the budget must be in the answer exactly as planted. Any
    other case must have no hit for its guide at its place. A case that names
    no guide must have no hit for any guide at its place.
    """
    by_guide = {(g, c, p, s) for g, c, p, s, _w, _m in want}
    by_place = {(c, p, s) for _g, c, p, s, _w, _m in want}
    bad = []
    for label, gid, name, start, strand, window, mm in cases:
        if mm is not None and mm <= max_mm:
            good = (gid, name, start, strand, window, mm) in want
        elif gid is None:
            good = (name, start, strand) not in by_place
        else:
            good = (gid, name, start, strand) not in by_guide
        if not good and label not in bad:
            bad.append(label)
    return bad


def untwinned(cases, panel, pam):
    """Return the labels of the planted cases that hold an N and would still
    not be a hit for their guide with every N replaced by the base it stands
    in for.

    `unmet` asks only that a case out of the expected answer has no hit at its
    place, which a case broken in some other way satisfies as well. Such a
    case is out of the answer for a reason other than the rule for N, so it
    cannot catch an engine that gets that rule wrong.
    """
    spacers = dict(panel)
    bad = []
    for label, gid, _name, _start, _strand, window, _mm in cases:
        if gid is None or window is None or "N" not in window:
            continue
        clean = spacers[gid] + pam_bases(pam, "A")
        twin = "".join(c if w == "N" else w for w, c in zip(window, clean))
        hits = oracle([("twin", twin)], [(gid, spacers[gid])], pam, 0)
        if not any(h[2] == 0 and h[3] == "+" for h in hits) \
                and label not in bad:
            bad.append(label)
    return bad


def packed_length(records):
    """Return the length of `records` once scan.py --pack joins them into one
    buffer."""
    return (sum(len(seq) for _name, seq in records)
            + len(PACK_SEPARATOR) * (len(records) - 1))


def across_joins(records, panel, pam, max_mm):
    """Count, per strand, the hits that do not fit inside one record when the
    records are packed into one buffer.

    The records are joined as scan.py --pack joins them, and the oracle finds
    the hits. A packed scan has to drop every hit counted here.
    """
    spans, off = [], 0
    for _name, seq in records:
        spans.append((off, off + len(seq)))
        off += len(seq) + len(PACK_SEPARATOR)
    packed = PACK_SEPARATOR.join(seq for _name, seq in records)
    count = {"+": 0, "-": 0}
    for _g, _c, start, strand, window, _m in oracle(
            [("packed", packed)], panel, pam, max_mm):
        if not any(lo <= start and start + len(window) <= hi
                   for lo, hi in spans):
            count[strand] += 1
    return count


def read_hits(path):
    """Return the distinct hits in a canonical hit table, and the number of
    rows that repeat one."""
    got = set()
    dup = 0
    with open(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            key = (f[0], f[1], int(f[2]), f[3], f[4], int(f[5]))
            if key in got:
                dup += 1
            got.add(key)
    return got, dup


def scan_packed(fa, gp, args, pack, out):
    """Run scan.py with --pack over the test genome, writing its hits to `out`.

    Return the distinct hits and the number of rows that repeat one. Also
    return, as text, the number of windows that scan.py says it dropped for
    straddling a join. That number is '?' when its log does not say.
    """
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "scan.py"),
                        fa, "--guides", gp, "--pam", args.pam,
                        "--max-mm", str(args.max_mm), "--pack", str(pack),
                        "-o", out], capture_output=True, text=True)
    if r.returncode != 0:
        sys.stderr.write(r.stderr)
        sys.exit(f"FAIL: scan.py --pack {pack} exited {r.returncode}")
    dropped = re.search(r"(\d+) straddling a pack join dropped", r.stderr)
    got, dup = read_hits(out)
    return got, dup, dropped.group(1) if dropped else "?"


def show(label, rows, where, limit=12):
    """Print up to `limit` of the hits in `rows` under `label`. Follow each
    with what `where` says about it, if anything."""
    if not rows:
        return
    print(f"{label} ({len(rows)}):")
    for h in sorted(rows)[:limit]:
        note = where(h)
        print(f"   {h[0]} {h[1]} {h[2]} {h[3]} {h[4]} mm={h[5]}"
              + (f"   [{note}]" if note else ""))
    if len(rows) > limit:
        print(f"   ... and {len(rows) - limit} more")
    print()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default="scan")
    ap.add_argument("--pam", default="NGG")
    ap.add_argument("--max-mm", type=int, default=3)
    ap.add_argument("--guides", default=None,
                    help="panel to test with; a built-in one is used if the "
                         "panel is not given")
    ap.add_argument("--command", default=None)
    ap.add_argument("--map", default=None)
    ap.add_argument("--start-base", type=int, default=0)
    ap.add_argument("--delim", default="tab")
    ap.add_argument("--skip", type=int, default=0)
    ap.add_argument("--device", default=None,
                    help="cas-offinder device (C, G or A), passed on to "
                         "engine.py")
    ap.add_argument("--tmpdir", default=None, metavar="DIR",
                    help="where to put the test's work directory "
                         "[$TMPDIR, else the system temp directory]")
    ap.add_argument("--keep", default=None,
                    help="write the test genome and hits here instead of a "
                         "temporary directory")
    args = ap.parse_args()

    if args.guides:
        panel = [(l.split()[0], l.split()[1].upper())
                 for l in open(args.guides) if l.strip() and l[0] != "#"]
    else:
        panel = [("conf01", "GTCTTAGTGGGCTAAAATCA"),
                 ("conf02", "CAGTTGTGAGCCACCACACC"),
                 ("conf03", "AAGGCCCCCTGCTCAGCCCG")]
    if len(panel) < 2:
        sys.exit("conformance needs at least two guides")
    if args.max_mm < 0:
        sys.exit("--max-mm cannot be negative")

    # --tmpdir, else TMPDIR, else the system temp directory, so that the
    # test runs from a read-only install. See engine.py.
    work = args.keep or tempfile.mkdtemp(prefix="conformance.",
                                         dir=args.tmpdir)
    os.makedirs(work, exist_ok=True)
    fa = os.path.join(work, "conformance.fa")
    gp = os.path.join(work, "conformance.guides")
    hits = os.path.join(work, "conformance.hits.tsv")

    records, cases, skipped = make_genome(panel, args.pam, args.max_mm)
    with open(fa, "w") as fh:
        for name, seq in records:
            # A contig name is the first word of a header, so the rest of the
            # line must not reach the hit table. An engine that reports the
            # whole header line fails here.
            fh.write(f">{name} planted test record\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    with open(gp, "w") as fh:
        for gid, spacer in panel:
            fh.write(f"{gid}\t{spacer}\n")

    want = oracle(records, panel, args.pam, args.max_mm)
    print(f"test genome      {len(records)} records, "
          f"{sum(len(s) for _n, s in records):,} bp")
    print(f"oracle expects   {len(want):,} hits "
          f"(pam={args.pam}, max_mm={args.max_mm}, guides={len(panel)})")

    # Check the genome before any engine runs, so that a failure after this
    # point is about the engine. A case whose intended outcome is missing
    # from the expected answer tests nothing, and every engine would pass it.
    for what in skipped:
        print(f"NOTE: not planting {what}")
    broken = unmet(cases, want, args.max_mm) + untwinned(cases, panel,
                                                         args.pam)
    for label in broken:
        print(f"BROKEN CASE: {label}")
    if broken:
        sys.exit("FAIL: the expected answer does not give these planted "
                 "cases their intended outcome. The test genome is at fault, "
                 "not the engine.")
    print(f"planted cases    {len({c[0] for c in cases})}, each with its "
          f"intended outcome in the expected answer")
    # Only the scan engine is run packed below, so only it needs these
    # records to make a window across a join.
    if args.engine == "scan":
        if args.max_mm == 0:
            print("pack joins       none can pass at max_mm 0, because a "
                  "window across a join holds an N")
        else:
            joins = across_joins(records, panel, args.pam, args.max_mm)
            print(f"pack joins       {joins['+']} plus-strand and "
                  f"{joins['-']} minus-strand windows pass across a join "
                  f"when packed")
            if not (joins["+"] and joins["-"]):
                sys.exit("FAIL: the conf_join_* records no longer make a "
                         "window across a join on each strand, so the packed "
                         "scan goes untested. The test genome is at fault, "
                         "not the engine.")

    cmd = [sys.executable, "-I", os.path.join(HERE, "engine.py"),
           "--engine", args.engine, "--layer", fa, "--guides", gp,
           "--pam", args.pam, "--max-mm", str(args.max_mm), "-o", hits]
    for flag, val in (("--command", args.command), ("--map", args.map),
                      ("--delim", args.delim), ("--device", args.device),
                      ("--tmpdir", args.tmpdir)):
        if val:
            cmd += [flag, val]
    if args.start_base:
        cmd += ["--start-base", str(args.start_base)]
    if args.skip:
        cmd += ["--skip", str(args.skip)]
    r = subprocess.run(cmd)
    if r.returncode != 0:
        sys.exit(f"FAIL: engine.py exited {r.returncode}")

    got, dup = read_hits(hits)
    missing = want - got
    extra = got - want
    print(f"engine returned  {len(got):,} distinct hits"
          + (f" ({dup} duplicate rows)" if dup else ""))
    print()

    # Label each disagreement with the planted case at its place, which says
    # what the disagreement is about. Also label a window that does not fit
    # inside its record, since no record can spell it.
    planted = {(c[2], c[3], c[4]): c[0] for c in cases}
    lengths = {name: len(seq) for name, seq in records}

    def where(h):
        """Return the label of the planted case at the place of hit `h`, or
        say that `h` does not fit inside its record."""
        if (h[1], h[2], h[3]) in planted:
            return planted[(h[1], h[2], h[3])]
        if h[1] in lengths and h[2] + len(h[4]) > lengths[h[1]]:
            return f"runs past the end of {h[1]}"
        if h[2] < 0:
            return f"starts before {h[1]}"
        return None

    show("MISSED by the engine, expected by the oracle", missing, where)
    show("REPORTED by the engine, not expected", extra, where)

    # A convention mismatch pairs each missed hit with an extra one that
    # differs from it only in the disputed field. Reporting those pairings
    # names the convention the engine actually follows, which is the one
    # thing a bare list of differences leaves the reader to work out.
    if missing and extra:
        shifts = {}
        for g, c, p, s, w, m in missing:
            for g2, c2, p2, s2, w2, m2 in extra:
                if (g, c, s, w, m) == (g2, c2, s2, w2, m2):
                    shifts[p2 - p] = shifts.get(p2 - p, 0) + 1
        if shifts:
            best = max(shifts.items(), key=lambda kv: kv[1])
            print(f"NOTE: {best[1]} disagreements are a constant offset of "
                  f"{best[0]:+d} in `start`. If that is the whole story, "
                  f"--start-base {best[0]} fixes it.")
        flipped = sum(1 for g, c, p, s, w, m in missing
                      if (g, c, p, "-" if s == "+" else "+", revcomp(w), m)
                      in extra)
        if flipped:
            print(f"NOTE: {flipped} disagreements match after flipping "
                  f"strand and reverse-complementing the window: the engine "
                  f"reports the forward strand where this interface wants the "
                  f"strand as read.")

    # A repeated row fails the check too. It would double the count of a hit
    # without changing the set of hits.
    ok = not missing and not extra and not dup
    if args.engine == "scan":
        # Run scan.py packed, as the whole-genome scans run it, since
        # engine.py runs it unpacked. Pack the genome into one buffer, then
        # into two. scan.py starts a new buffer when the next record would
        # not fit. The second size fits records 1 and 2 in one buffer and
        # records 3 to 6 in another, and a buffer that holds records 1 and 2
        # has no room for record 3. So each join between records 3 to 6 stays
        # inside a buffer.
        split = max(packed_length(records[:2]), packed_length(records[2:]))
        packed = []
        for pack in (WHOLE_GENOME_PACK, split):
            out = os.path.join(work, f"conformance.pack{pack}.tsv")
            got_p, dup_p, dropped = scan_packed(fa, gp, args, pack, out)
            print(f"packed scan      --pack {pack}: {len(got_p):,} distinct "
                  f"hits" + (f" ({dup_p} duplicate rows)" if dup_p else "")
                  + f", {dropped} straddling a pack join dropped")
            packed.append((pack, got_p))
            ok = ok and got_p == want and not dup_p
        print()
        for pack, got_p in packed:
            show(f"MISSED by scan.py --pack {pack}, expected by the oracle",
                 want - got_p, where)
            show(f"REPORTED by scan.py --pack {pack}, not expected",
                 got_p - want, where)

    print("VERDICT:", "PASS" if ok else "FAIL")
    # The test genome and the hit tables are the evidence for a failure, so
    # keep them when the verdict is FAIL and when --keep names a directory.
    # A sweep over the PAMs and the budgets is 30 runs, and keeping the files
    # of a run that passed only fills the checkout.
    if not args.keep:
        if ok:
            shutil.rmtree(work, ignore_errors=True)
        else:
            print(f"(test files in {work})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
