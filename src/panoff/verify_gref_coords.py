#!/usr/bin/env python3
"""Check that each reported source coordinate really holds its window.

The report claims a window sits at source_path:source_start-source_end on a
given strand. The haplotype paths of the same graph are the independent copy
of that sequence, so reading the bases there either reproduces the window or
proves the coordinate arithmetic wrong. Paths are stored as clipped subranges
(name#hap#contig#phase[start-end]), so a claim is checked against whichever
subrange record contains it.
"""
import re
import sys
from collections import defaultdict

_RC = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def revcomp(s):
    return s.translate(_RC)[::-1]


WANTED_COLUMNS = ("window", "source_path", "source_start", "source_end",
                  "source_strand", "gref_contig")
# How the window sits on its gref footprint. A report written before junction
# tigs could be placed carries no such column, and every placement in one came
# out of a gref record read base for base, so every claim in it is exact.
FIT_COLUMN = "gref_match"

want = defaultdict(list)   # bare contig name -> claims
rows = 0
col = None
skipped = defaultdict(int)   # gref_match value -> claims not checked
with open(sys.argv[1]) as fh:
    for line in fh:
        if line[0] == "#":
            # The columns are found by name, because a report carries whatever
            # columns its own input had before gref_report.py's twelve.
            # Counting from the left instead reads the claim out of whichever
            # columns happen to sit there, and compares each window against
            # unrelated bases.
            if col is None:
                hdr = line.rstrip("\n").lstrip("#").split("\t")
                missing = [c for c in WANTED_COLUMNS if c not in hdr]
                if missing:
                    sys.exit(f"FATAL: {sys.argv[1]} names no "
                             f"{', '.join(missing)} column. Give it the "
                             f"output of gref_report.py, which writes them.")
                col = {c: hdr.index(c) for c in WANTED_COLUMNS}
                if FIT_COLUMN in hdr:
                    col[FIT_COLUMN] = hdr.index(FIT_COLUMN)
                else:
                    print(f"{sys.argv[1]} names no {FIT_COLUMN} column, so "
                          f"every placement in it is read as an exact fit.")
            continue
        if col is None:
            sys.exit(f"FATAL: {sys.argv[1]} has no header line, so its "
                     f"columns cannot be found by name. Give it the output "
                     f"of gref_report.py.")
        f = line.rstrip("\n").split("\t")
        if f[col["source_path"]] == ".":
            continue
        # Only an exact fit claims that the coordinate spells the window. A
        # window in a junction tig is placed at the gref footprint it departs
        # from, so reading the source there returns the reference's bases,
        # not the window's, and comparing them would report every junction
        # window as wrong.
        fit = f[col[FIT_COLUMN]] if FIT_COLUMN in col else "exact"
        if fit != "exact":
            skipped[fit] += 1
            continue
        rows += 1
        want[f[col["source_path"]]].append(
            (f[col["window"]], int(f[col["source_start"]]),
             int(f[col["source_end"]]), f[col["source_strand"]],
             f[col["gref_contig"]]))

ok = bad = unchecked = 0
examples = []
name = None
chunks = []

# A clipped path carries its subrange in the name, as [start-end] at the end.
SUBRANGE = re.compile(r"^(.*)\[(\d+)-(\d+)\]$")
# A haplotype path cut where phasing is unknown carries a phase block number
# after its contig, as a final #<digits>. PanSN forbids # inside a field, so a
# contig name cannot end that way and nothing else can be taken for one.
PHASE_BLOCK = re.compile(r"^(.*)#\d+$")


def parse_path_name(name):
    """Return (names this path could be claimed under, subrange start, end).

    The segs table names a haplotype contig the way the assembly does, and a
    path in the graph carries two things the table does not: a phase block
    number and a subrange. Both come off before the name is used to look up a
    claim. Both are optional, so the name is offered with and without the
    phase block rather than being required to have one; requiring it drops
    every claim on a path that carries none, and reports them as unchecked.

    The end is None when the name carries no subrange, because then the path
    spells its contig from offset 0 and its own length gives the end.
    """
    start, end = 0, None
    m = SUBRANGE.match(name)
    if m:
        name, start, end = m.group(1), int(m.group(2)), int(m.group(3))
    m = PHASE_BLOCK.match(name)
    names = (name, m.group(1)) if m else (name,)
    return names, start, end


def claimed(name):
    """Whether any claim names the contig this path spells."""
    names, _start, _end = parse_path_name(name)
    return any(x in want for x in names)


def check(name, seq):
    global ok, bad, unchecked
    names, a, b = parse_path_name(name)
    bare = next((x for x in names if x in want), None)
    if bare is None:
        return
    if b is None:
        b = a + len(seq)
    for win, s0, s1, strand, frag in want.get(bare, ()):
        if s0 < a or s1 > b:
            continue
        # A source offset can only be read from a path whose name subrange is
        # as long as the sequence it spells. One chr20 path disagrees by 15.7
        # Mbp, and reading at an offset there would compare the window
        # against unrelated bases and report a false mismatch.
        if b - a != len(seq):
            continue
        got = seq[s0 - a:s1 - a]
        exp = win if strand == "+" else revcomp(win)
        if got == exp:
            ok += 1
        else:
            bad += 1
            if len(examples) < 5:
                examples.append((bare, s0, strand, frag, exp, got))


fh = sys.stdin if sys.argv[2] == "-" else open(sys.argv[2])
keep = False
with fh:
    for line in fh:
        if line[0] == ">":
            if name is not None:
                check(name, "".join(chunks))
            name, chunks = line[1:].rstrip("\n"), []
            # Most records hold none of the claims, and this input is whole
            # haplotypes, so reading one of those into memory buys nothing.
            keep = claimed(name)
        elif keep:
            chunks.append(line.rstrip("\n"))
if name is not None:
    check(name, "".join(chunks))

claims = sum(len(v) for v in want.values())
unchecked = claims - ok - bad
print(f"claims with a source coordinate : {claims:,}")
print(f"  bases match at that coordinate: {ok:,}")
print(f"  bases DISAGREE               : {bad:,}")
print(f"  no subrange record contains it: {unchecked:,}")
for fit in sorted(skipped):
    print(f"not checked, a {fit} against the gref: {skipped[fit]:,}")
for e in examples:
    print(f"    {e[0]}:{e[1]} {e[2]} {e[3]} expected {e[4]} got {e[5]}")
print("VERDICT:", "ALL MATCH" if bad == 0 and ok == claims else
      "ok but some unchecked" if bad == 0 else "MISMATCHES PRESENT")
# A mismatch means a reported coordinate does not hold the window it claims,
# which is the one thing this script exists to catch. Leaving with success
# lets `make smoke` and the Docker build pass over it in silence.
if bad:
    sys.exit(1)
