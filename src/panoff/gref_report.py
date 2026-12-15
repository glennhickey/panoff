#!/usr/bin/env python3
"""
Put reported off-target windows into gref coordinates.

The search itself works on graph structure alone. A hit in the non-reference
layers is identified by the layer record it was found in, and a run record's
header carries an anchor: the offset, along the reference contig, of the first
base of the last reference node the walk visited before that record. An anchor
locates a window only loosely. It names a point where the window occupies an
interval, and it is the start of a node rather than the junction itself, so it
falls short of the junction by that node's length. It depends on the order the
walk took, and two different graph positions can share one anchor.

gref supplies a coordinate system. Its cover names every long non-reference
stretch, as in `gref_GRCh38#0#chr14_1234_alt`. The segs table then places each
name twice over. One placement is the assembly contig the sequence came from.
The other is the reference interval it hangs off. Together they report a
window as a position in a real assembly beside the reference locus a biologist
would look at.

The join reuses the scanner. Running it over the gref fragments with the same
panel yields (guide, window) -> (fragment, offset), which is the whole join
key:

    vg paths -x graph.gbz -F -p fragment-names.txt \\
      | scan.py - --guides G --pam NGG --max-mm 4 -o hits.gref.tsv

    gref_report.py --report pangenome-only.tsv --gref-hits hits.gref.tsv \\
                   --segs gref-segs.tsv.gz -o pangenome-only.gref.tsv

gref covers whole non-reference stretches that reach its minimum fragment
length. Two kinds of window fall outside that cover: one spanning a junction
between two nodes the reference already contains, and one inside a stretch
too short to become a fragment. Both come back with no placement, and
--runs-hits and --edges-hits tell the two apart.

The junction tigs of `vg unitigs -r` hold exactly those windows, and the GAF
of the same run says where each tig lies on the gref. So --tigs-gaf and
--tigs-hits place a hit that the gref cover alone cannot:

    gref_report.py --report pangenome-only.tsv --gref-hits hits.gref.tsv \\
                   --segs gref-segs.tsv --tigs-gaf tigs.gaf \\
                   --tigs-hits hits.tigs.tsv -o pangenome-only.gref.tsv

A cover built before vg 1.79.0 carries each placement in the tig's FASTA
description instead, which --tigs reads in place of --tigs-gaf.
"""
import argparse
import atexit
import gzip
import os
import re
import sys
from collections import Counter, defaultdict


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# The segs columns this reader uses, in the order the tuple it returns holds
# them, each with how to read the text. `vg paths --gref-segs` writes a BED6 on
# the source haplotype followed by the reference interval the fragment hangs
# off, and names all ten columns in a header.
SEG_FIELDS = (("source_path", str), ("source_start", int),
              ("source_end", int), ("strand", str), ("ref_contig", str),
              ("ref_start", int), ("ref_end", int), ("top_level_snarl", str))
SEG_NAME_COLUMN = "gref_contig"
# The only column a table may leave out. Nothing is computed from it; it is
# carried into the report as it was given.
SEG_OPTIONAL = ("top_level_snarl",)
# Where each column sits when the table carries no header at all. Columns 1-6
# are a BED6, so the fragment name is column 4 and its orientation column 6.
SEG_POSITIONS = {"source_path": 0, "source_start": 1, "source_end": 2,
                 SEG_NAME_COLUMN: 3, "strand": 5, "ref_contig": 6,
                 "ref_start": 7, "ref_end": 8, "top_level_snarl": 9}


def seg_plan(path, col):
    """Where to read each field of a segs row, and how short a row may be.

    Return the column holding the fragment name, a (column, reader) pair per
    field of the tuple `read_segs` builds, and the number of columns a row
    needs before any field this reader cannot do without is missing. A field
    `SEG_OPTIONAL` names gets a column of None, which reads as a dot.
    """
    missing = [c for c in (SEG_NAME_COLUMN,) + tuple(n for n, _r in SEG_FIELDS)
               if c not in col and c not in SEG_OPTIONAL]
    if missing:
        sys.exit(f"FATAL: {path} names no {', '.join(missing)} column. Give "
                 f"the table vg paths --gref-segs writes, or one with no "
                 f"header at all, which is read as a BED6 followed by the "
                 f"reference interval.")
    plan = [(col.get(name), reader) for name, reader in SEG_FIELDS]
    need = 1 + max([col[SEG_NAME_COLUMN]]
                   + [col[name] for name, _reader in SEG_FIELDS
                      if name not in SEG_OPTIONAL])
    return col[SEG_NAME_COLUMN], plan, need


def read_segs(path):
    """gref fragment name -> its placement on source assembly and reference.

    The columns are found by name in the table's own header. A segs table is
    written by whoever built the gref, and its layout has turned over before.
    Counting from the left instead reads the source interval out of whichever
    columns happen to sit there, and places every window at a coordinate
    belonging to something else.

    A table with no header is read at the positions `SEG_POSITIONS` gives, so
    that a hand-cut table still works.
    """
    segs = {}
    plan = None
    short = 0
    with opener(path) as fh:
        for line in fh:
            if line[0] == "#":
                if plan is None:
                    hdr = line.rstrip("\n").lstrip("#").split("\t")
                    plan = seg_plan(path, {c: i for i, c in enumerate(hdr)})
                continue
            if plan is None:
                plan = seg_plan(path, SEG_POSITIONS)
            name_at, fields, need = plan
            f = line.rstrip("\n").split("\t")
            if len(f) < need:
                short += 1
                continue
            segs[f[name_at]] = tuple(
                reader(f[i]) if i is not None and i < len(f) else "."
                for i, reader in fields)
    # A row too short to hold the fields the plan asks for is not a fragment
    # this tool can place. Dropping it quietly would report every window in it
    # as unplaceable and give the reader no cause, so say how many went and
    # name the layout that produces a table of short rows: vg wrote seven
    # unlabelled columns until 1.77.0, and the header arrived with the tenth.
    if short:
        where = f"{short:,} of {short + len(segs):,} rows in {path}"
        if not segs:
            sys.exit(f"FATAL: every row of {path} is too short to read "
                     f"({short:,} rows). A segs table from vg before 1.77.0 "
                     f"carries seven unlabelled columns and no header, which "
                     f"this reader cannot place. Rebuild the cover with vg "
                     f"1.77.0 or later.")
        sys.stderr.write(f"WARNING: skipped {where}: too short to hold the "
                         f"columns the header names. Fragments in them get no "
                         f"placement.\n")
    return segs


# A gref cover names the path that follows the reference `gref_<reference
# contig>`, and numbers the fragments it cuts out of the haplotypes off that
# name as `gref_<reference contig>_<N>_alt`. vg's GrefCover::is_gref_fragment
# draws the same line; the two have to agree, because a fragment belongs in the
# segs table and the reference-following path does not.
GREF_PREFIX = "gref_"
GREF_FRAGMENT = re.compile(r"_\d+_alt(?:\[\d+(?:-\d+)?\])?$")


def is_gref_fragment(name):
    """Whether this gref path is a fragment cut out of a haplotype."""
    return name.startswith(GREF_PREFIX) and bool(GREF_FRAGMENT.search(name))


TIG_SEGMENT = re.compile(r"^(\S+?):(\d+)-(\d+):([+-]):(.+)$")

# A placement segment with no CIGAR: the part of a gref path a stretch of the
# tig lies on, and nothing about how the two differ. vg 1.79.0 writes this form
# in the tig FASTA description and keeps the CIGAR for the GAF.
TIG_REGION = re.compile(r"^(\S+?):(\d+)-(\d+):([+-])$")

# What `vg unitigs --gaf` calls the placement on each of the GAF's lines. The
# tag holds the same text the older tig FASTA description held.
GAF_PLACEMENT_TAG = "gr:Z:"

# A tig that lies on no gref path. The GAF spells it with the tig's length, and
# vg 1.79.0's FASTA description spells it bare.
UNPLACED = "*"


def read_tigs_gaf(path, names):
    """Tig name -> (placement, length) from the GAF `vg unitigs --gaf` writes.

    The placement is the `gr:Z` tag, which carries a CIGAR for every segment.
    Column 1 holds the tig's name and column 2 its length, so one GAF says
    everything about a tig that `align_tig` needs and the tig FASTA is not read
    at all. Every vg that has `vg unitigs` writes this tag, which the FASTA
    description stopped carrying in vg 1.79.0, so reading the GAF is the one
    way that works whichever vg built the cover.

    A tig that touches no gref path gets a placement of None, as in `read_tigs`.
    """
    tigs = {}
    with opener(path) as fh:
        for line in fh:
            if line[0] == "@":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or f[0] not in names:
                continue
            text = next((t[len(GAF_PLACEMENT_TAG):] for t in f[12:]
                         if t.startswith(GAF_PLACEMENT_TAG)), None)
            if text is None:
                sys.exit(f"FATAL: {path} line for tig {f[0]} carries no "
                         f"{GAF_PLACEMENT_TAG} tag. Give the GAF of a "
                         f"`vg unitigs --gref --gaf` run; without --gref the "
                         f"tigs are not placed on the gref at all.")
            unplaced = text == UNPLACED or text.startswith(UNPLACED + ":")
            tigs[f[0]] = (None if unplaced else text, int(f[1]))
    return tigs


def read_tigs(path, names):
    """Tig name -> (placement, length) for the named tigs only.

    A whole-genome tig layer is tens of millions of records, so only the tigs
    a reported window was found in are kept, as `read_hits` does for hits.

    vg wrote a tig's placement, CIGAR and all, in its FASTA description up to
    vg 1.78.0. From vg 1.79.0 the description holds the region alone and the
    CIGAR moved to the GAF, so this reader is for a cover built by an older vg
    and `read_tigs_gaf` is for everything else. A description with no CIGAR is
    refused rather than placed, because the CIGAR is what turns a tig offset
    into a gref offset.

    A tig that touches no gref path gets a placement of None rather than being
    left out, so that a hit in one reports as unplaceable instead of as a tig
    the layer never held.
    """
    tigs = {}
    keep, desc, length = None, None, 0
    with opener(path) as fh:
        for line in fh:
            if line[0] == ">":
                if keep:
                    tigs[keep] = (desc, length)
                field = line[1:].rstrip("\n").split(None, 1)
                text = field[1] if len(field) > 1 else ""
                if text and TIG_REGION.match(text.split(",")[0]):
                    sys.exit(
                        f"FATAL: the placement in {path} carries no CIGAR "
                        f"({text.split(',')[0]!r}). vg 1.79.0 and later write "
                        f"the CIGAR only in the GAF of a `vg unitigs --gaf` "
                        f"run, and a window cannot be placed without it. "
                        f"Rebuild the cover so that the GAF is written, and "
                        f"pass it as --tigs-gaf in place of --tigs.")
                keep = field[0] if field[0] in names else None
                unplaced = text == UNPLACED or text.startswith(UNPLACED + ":")
                desc = None if not text or unplaced else text
                length = 0
            elif keep:
                length += len(line.strip())
    if keep:
        tigs[keep] = (desc, length)
    return tigs


def align_tig(desc, tig_len):
    """Yield (tig offset, gref path, gref offset, op, segment) per column.

    A placement is comma-separated PATH:START-END:STRAND:CIGAR segments that
    are 1-based and inclusive, with each CIGAR in gref-path order. The
    segments run consecutively along the tig, so their CIGARs' query lengths
    sum to the tig's length. A '-' segment reads the gref in reverse, so
    advancing along the path walks back along the tig.

    A column the gref has no base for, from a CIGAR I, yields None for the
    gref offset. The gref offsets yielded are 0-based, and the op is the
    CIGAR operation that produced the column.

    The segment yielded is (its number in the placement, its strand). Two
    segments of one placement are two separate alignments, so a caller that
    wants one interval has to know which of them a column came from.
    """
    q0 = 0
    for seg_index, text in enumerate(desc.split(",")):
        field = TIG_SEGMENT.match(text)
        if not field:
            raise ValueError(f"cannot read placement segment {text!r}")
        path, start, end = field.group(1), int(field.group(2)), int(field.group(3))
        strand, cigar = field.group(4), field.group(5)
        ops = [(int(n), op) for n, op in re.findall(r"(\d+)([=XID])", cigar)]
        query_len = sum(n for n, op in ops if op in "=XI")
        g = start - 1
        # Path order runs forward along the tig for '+' and backward for '-'.
        q = q0 if strand == "+" else q0 + query_len - 1
        step = 1 if strand == "+" else -1
        seg = (seg_index, strand)
        for n, op in ops:
            for _ in range(n):
                if op in "=X":
                    yield (q, path, g, op, seg)
                    q += step
                    g += 1
                elif op == "I":
                    yield (q, path, None, op, seg)
                    q += step
                else:
                    g += 1
        if g != end:
            raise ValueError(f"{text}: CIGAR ends at {g}, interval ends at {end}")
        q0 += query_len
    if q0 != tig_len:
        raise ValueError(f"placement covers {q0} of {tig_len} tig bases")


def gref_interval(desc, tig_len, offset, length):
    """Return (gref path, start, end, kind, strand) for a window in a tig.

    The interval is the window's footprint on one gref path, 0-based and
    half-open. It says where the window lies, not what it spells: a junction
    tig exists because its sequence departs from the gref, so a window in one
    rarely matches the footprint base for base. `kind` says how it departs:

      exact         the footprint spells the window
      substitution  same width, and at least one base differs
      insertion     the window holds bases the gref does not
      deletion      the footprint holds gref bases the window does not
      both          an insertion and a deletion

    Only `exact` licenses reading the window out of the reference. The others
    name where the window lies, which is the most any coordinate can say
    about sequence the reference does not carry.

    `strand` is the strand of the gref path the window reads along, which is
    the strand of the placement segment it fell in.

    Return None when no single footprint describes the window: when it is
    entirely sequence the gref lacks, when it reaches across a junction
    between two gref paths, or when it reaches across a junction between two
    segments that do not join up on one gref path. Such a window is a
    two-locus object and one coordinate would misreport it.
    """
    columns = [(path, g, op, seg)
               for q, path, g, op, seg in align_tig(desc, tig_len)
               if offset <= q < offset + length]
    on_gref = [(path, g, seg) for path, g, _op, seg in columns
               if g is not None]
    if not on_gref:
        return None
    paths = {path for path, _g, _seg in on_gref}
    if len(paths) > 1:
        return None
    path = paths.pop()
    # Each segment the window touches covers one stretch of the gref path.
    # Those stretches describe one interval only if they join up end to start
    # in one direction: a gap between them is a second locus, and two strands
    # mean the window reads the same path both ways. Taking the extremes
    # regardless turns a 21 kb jump into a 21 kb deletion, which reads as a
    # coordinate rather than as the two-locus object it is.
    span = {}
    for _p, g, seg in on_gref:
        lo, hi = span.get(seg, (g, g))
        span[seg] = (min(lo, g), max(hi, g))
    strands = {strand for _index, strand in span}
    if len(strands) > 1:
        return None
    stretches = sorted(span.values())
    for (_lo, prev_hi), (next_lo, _hi) in zip(stretches, stretches[1:]):
        if next_lo != prev_hi + 1:
            return None
    lo = stretches[0][0]
    hi = stretches[-1][1]
    inserted = len(columns) - len(on_gref)
    deleted = (hi - lo + 1) - len(on_gref)
    kind = ("both" if inserted and deleted else
            "insertion" if inserted else
            "deletion" if deleted else
            "substitution" if any(op == "X" for _p, _g, op, _s in columns)
            else "exact")
    return (path, lo, hi + 1, kind, strands.pop())


def read_report(path):
    """The rows to annotate, the header to pass through, and two column numbers.

    The guide and window columns are found by name in the header, so that the
    bare pangenome-only list and the wider table locus.py writes both work
    without the caller saying which is which. A report with no header at all
    is read as guide and window in its first two columns. Every other column
    is carried through untouched.
    """
    hdr, rows = None, []
    with opener(path) as fh:
        for line in fh:
            if line[0] == "#":
                if hdr is None:
                    hdr = line.rstrip("\n").lstrip("#").split("\t")
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                rows.append(f)
    if hdr is None:
        return ["guide", "window"], rows, 0, 1
    # Naming the columns beats counting them: a report whose guide column is
    # not where this reader assumed would otherwise be joined on the wrong
    # field and come back with nothing placed, which reads as a cover that
    # places nothing rather than as a mistake.
    missing = [c for c in ("guide", "window") if c not in hdr]
    if missing:
        sys.exit(f"FATAL: {path} has a header that names no "
                 f"{' or '.join(missing)} column: {hdr}. A report needs a "
                 f"#guide and #window column, or no header at all, in which "
                 f"case the first two columns are read as those.")
    return hdr, rows, hdr.index("guide"), hdr.index("window")


def read_hits(path, wanted):
    """(guide, window) -> [(contig, start, strand, span, fit), ...] for wanted.

    The span is how many bases of the contig the window covers, which is its
    own length for a hit read straight out of a FASTA record. A tig hit is
    carried onto the gref later and can cover a different number of gref
    bases, so every place states its span rather than the caller assuming one.

    The fit is "exact" here, because a window read straight out of a gref
    record is spelled by the interval it was read from.

    Dropping unwanted keys as they are read holds memory to the size of the
    report. A scan of a whole layer can carry millions of hits that no
    reported window asks about.
    """
    out = defaultdict(list)
    with opener(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            k = (f[0], f[4])
            if k in wanted:
                out[k].append((f[1], int(f[2]), f[3], len(f[4]), "exact"))
    return out


def read_keys(path, wanted):
    """The subset of wanted (guide, window) keys that appear in a hits file."""
    seen = set()
    with opener(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                k = (f[0], f[4])
                if k in wanted:
                    seen.add(k)
    return seen


def to_source(seg, offset, length):
    """Return the half-open source interval a window occupies, forward strand.

    A '-' fragment spells the reverse complement of its source interval. So
    fragment offset f sits at source position source_end - 1 - f, and a window
    starting at f runs backwards from there. The returned interval is forward
    on the source contig for either orientation.

    The strand the window sits on relative to the source is not returned. It
    composes this fragment's orientation with the strand the window was read
    from, and only the caller knows the second.
    """
    s_start, s_end, strand = seg[1], seg[2], seg[3]
    if strand == "-":
        return s_end - offset - length, s_end - offset
    return s_start + offset, s_start + offset + length


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", required=True,
                    help="windows to annotate; cols 1-2 are guide, window")
    ap.add_argument("--gref-hits", required=True,
                    help="scan.py output over the gref fragment FASTA")
    ap.add_argument("--segs", required=True,
                    help="gref segs table from vg paths --gref-segs")
    ap.add_argument("--runs-hits", default=None,
                    help="scan.py output over the run layer, to say whether "
                         "an unplaced window was in a run at all")
    ap.add_argument("--edges-hits", default=None,
                    help="scan.py output over the edge layer, likewise")
    ap.add_argument("--tigs-hits", default=None,
                    help="scan.py output over the junction tig layer of "
                         "vg unitigs -r; needs --tigs-gaf to place a hit")
    ap.add_argument("--tigs-gaf", default=None,
                    help="the GAF of the same `vg unitigs --gref --gaf` run, "
                         "whose gr:Z tag carries each tig's placement on the "
                         "gref; works with every vg that has vg unitigs")
    ap.add_argument("--tigs", default=None,
                    help="the junction tig FASTA, for a cover built before "
                         "vg 1.79.0, when the description still carried the "
                         "placement; --tigs-gaf is the way for any other")
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    if (args.tigs or args.tigs_gaf) and not args.tigs_hits:
        sys.exit("--tigs and --tigs-gaf place the hits that --tigs-hits "
                 "names, so they do nothing on their own.")
    if args.tigs and args.tigs_gaf:
        sys.exit("Give --tigs-gaf or --tigs, not both. They are two ways to "
                 "read one run's placements, and a cover built by vg 1.79.0 "
                 "or later has them only in the GAF.")

    segs = read_segs(args.segs)
    hdr, rows, gcol, wcol = read_report(args.report)
    wanted = {(r[gcol], r[wcol]) for r in rows}
    hits = read_hits(args.gref_hits, wanted)
    in_runs = read_keys(args.runs_hits, wanted) if args.runs_hits else None
    in_edges = read_keys(args.edges_hits, wanted) if args.edges_hits else None

    # A tig hit becomes a gref placement, so that one code path below reports
    # both. Reading the hits first holds the tig layer read to the tigs some
    # reported window was found in.
    tig_hits = read_hits(args.tigs_hits, wanted) if args.tigs_hits else {}
    in_tigs = set(tig_hits)
    wanted_tigs = {c for v in tig_hits.values() for c, *_rest in v}
    if args.tigs_gaf:
        tigs = read_tigs_gaf(args.tigs_gaf, wanted_tigs)
    elif args.tigs:
        tigs = read_tigs(args.tigs, wanted_tigs)
    else:
        tigs = {}
    footprint = Counter()
    for key, places in tig_hits.items():
        length = len(key[1])
        # One window usually lies in several overlapping tigs, which place it
        # at the same spot, so the footprints are collected in a set. Writing
        # one row per tig would multiply the report and overstate how many
        # places the window has.
        found = set()
        for name, offset, strand, _span, _fit in places:
            if name not in tigs:
                sys.exit(f"FATAL: tig {name} is in {args.tigs_hits} but "
                         f"not in {args.tigs_gaf or args.tigs}. The hits and "
                         f"the placements must come from the same run of "
                         f"vg unitigs, which numbers the tigs afresh each "
                         f"time and has renumbered them between versions.")
            desc, tig_len = tigs[name]
            if desc is None:
                footprint["no gref path under the tig"] += 1
                continue
            at = gref_interval(desc, tig_len, offset, length)
            if at is None:
                footprint["window spans no single gref interval"] += 1
                continue
            path, lo, hi, kind, seg_strand = at
            footprint[kind] += 1
            # The window was read off the tig, and the tig is laid on the gref
            # path by a segment with a strand of its own. Each reversal undoes
            # the other, so the window reads along the gref path forward when
            # the two agree. Carrying the tig's strand through instead reports
            # the window on the wrong strand of the source assembly, and makes
            # two tigs that place one window at one locus look like two
            # placements.
            on_gref = "+" if (seg_strand == "-") == (strand == "-") else "-"
            found.add((path, lo, on_gref, hi - lo, kind))
        hits.setdefault(key, []).extend(sorted(found))

    sys.stderr.write(f"[gref] {len(segs):,} gref fragments, "
                     f"{len(rows):,} report rows "
                     f"({len(wanted):,} distinct guide/window), "
                     f"{sum(len(v) for v in hits.values()):,} gref hits on "
                     f"{len(hits):,} of them\n")

    # The segs table names the fragments gref cut out of the haplotypes, and
    # not the gref path that follows the reference itself, which keeps the
    # reference's own coordinates. So a placement on a path the table does not
    # name is reported against the reference contig of the same name.
    def reference_contig(path):
        """The reference contig a gref path that is not in segs stands for."""
        return path[len(GREF_PREFIX):] if path.startswith(GREF_PREFIX) else path

    # A fragment named in the hits file but absent from the segs table means
    # the gref FASTA and the segs table came from different graphs. Fragment
    # numbering is per graph, so every window would then be placed at a
    # coordinate belonging to some other fragment.
    #
    # Only a fragment is looked for. The path that follows the reference is
    # also named gref_*, and the table does not name it, because it keeps the
    # reference's own coordinates rather than hanging off them. Exempting
    # every gref_* name instead exempts the fragments too, and then a segs
    # table cut short reports each missing fragment as a reference contig of
    # its own, named for the fragment: a ref_contig ending _alt.
    named = {c for v in hits.values() for c, *_rest in v}
    orphan = {c for c in named - set(segs) if is_gref_fragment(c)}
    if orphan:
        sys.exit(f"FATAL: {len(orphan):,} gref fragments in {args.gref_hits} "
                 f"are absent from {args.segs} (e.g. "
                 f"{sorted(orphan)[:3]}). The hits and the segs table must "
                 f"come from the same graph.")

    newcols = ["layer", "placements", "gref_match", "gref_contig",
               "gref_offset", "source_path", "source_start", "source_end",
               "source_strand", "ref_contig", "ref_start", "ref_end",
               "snarl"]
    # The bounds check below runs as each row is placed, so the report is
    # written under a .part name and renamed once every row has passed it. A
    # report cut short would otherwise read as a complete one that simply
    # places fewer windows.
    part = None if args.out in (None, "-") else args.out + ".part"

    def drop_part():
        """Remove the unfinished report, unless it was renamed into place."""
        if part and os.path.exists(part):
            os.remove(part)

    atexit.register(drop_part)
    out = sys.stdout if part is None else open(part, "w")
    out.write("#" + "\t".join(hdr + newcols) + "\n")

    stat = Counter()
    frags, sources, loci = set(), set(), set()
    per_row = Counter()
    for r in rows:
        key = (r[gcol], r[wcol])
        places = hits.get(key, [])
        if in_runs is None and in_edges is None and not in_tigs:
            layer = "."
        else:
            layer = "+".join(
                n for n, s in (("run", in_runs), ("edge", in_edges),
                               ("tig", in_tigs))
                if s is not None and key in s) or "."
        per_row[min(len(places), 5)] += 1
        if not places:
            stat["unplaced-run" if layer.startswith("run") else
                 "unplaced-edge" if layer == "edge" else
                 "unplaced-tig" if layer == "tig" else "unplaced"] += 1
            out.write("\t".join(r + [layer, "0"] + ["."] * 11) + "\n")
            continue
        stat["placed"] += 1
        for contig, start, strand, span, fit in sorted(places):
            seg = segs.get(contig)
            if seg is None:
                # A placement on the gref path that follows the reference. Its
                # offsets are the reference's own, and no assembly contig is
                # named, because a junction tig is sequence many haplotypes
                # share rather than an interval cut from one of them.
                out.write("\t".join(
                    r + [layer, str(len(places)), fit, contig, str(start),
                         ".", ".", ".", ".",
                         reference_contig(contig), str(start),
                         str(start + span), "."]) + "\n")
                frags.add(contig)
                loci.add((reference_contig(contig), start, start + span))
                continue
            s0, s1 = to_source(seg, start, span)
            # The window has to land inside the fragment it was found in. An
            # offset reaching past either end means the hits file and the segs
            # table disagree about how long that fragment is.
            if s0 < seg[1] or s1 > seg[2]:
                sys.exit(f"FATAL: {contig} offset {start}+{span} maps to "
                         f"{s0}-{s1}, outside the fragment's source interval "
                         f"{seg[1]}-{seg[2]}. Mismatched inputs.")
            # The window sits on the source's forward strand when the
            # fragment's orientation and the strand the window was read from
            # agree, because each reversal undoes the other.
            srcstrand = "+" if (seg[3] == "-") == (strand == "-") else "-"
            out.write("\t".join(
                r + [layer, str(len(places)), fit, contig, str(start),
                     seg[0], str(s0), str(s1), srcstrand,
                     seg[4], str(seg[5]), str(seg[6]), seg[7]]) + "\n")
            frags.add(contig)
            sources.add(seg[0])
            loci.add((seg[4], seg[5], seg[6]))
    if part is not None:
        out.close()
        os.replace(part, args.out)

    n = len(rows)
    sys.stderr.write(
        f"\nplaced in gref coordinates   {stat['placed']:,} / {n:,} "
        f"({100 * stat['placed'] / n:.1f}%)\n")
    for k, lbl in (("unplaced-run", "in a run gref dropped as too short"),
                   ("unplaced-edge", "in a junction context (no gref analogue)"),
                   ("unplaced-tig", "in a junction tig that gref cannot place"),
                   ("unplaced", "unplaced, layer unknown")):
        if stat[k]:
            sys.stderr.write(f"  {stat[k]:>8,}  {lbl}\n")
    if footprint:
        sys.stderr.write("\ntig hits, by how the window sits on its gref "
                         "footprint:\n")
        for lbl in ("exact", "substitution", "insertion", "deletion", "both",
                    "no gref path under the tig",
                    "window spans no single gref interval"):
            if footprint[lbl]:
                sys.stderr.write(f"  {footprint[lbl]:>8,}  {lbl}\n")
    sys.stderr.write(f"\n{len(frags):,} distinct gref fragments, "
                     f"{len(sources):,} source assembly contigs, "
                     f"{len(loci):,} distinct reference intervals\n")
    sys.stderr.write("\nfragments carrying a reported window, per window:\n")
    for k in sorted(per_row):
        lbl = f"{k}" if k < 5 else "5+"
        sys.stderr.write(f"  {lbl:>3}  {per_row[k]:>8,}\n")


if __name__ == "__main__":
    main()
