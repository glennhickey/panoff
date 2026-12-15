"""Check that a tig window becomes the right gref interval, or none at all.

Usage: gref_report_conformance.py [--gref-report PATH]

`gref_report.py` turns a hit in a junction tig into a coordinate on a gref
path, by walking the placement string in the tig's FASTA description. A
placement can hold several segments, and a segment can read the gref in
reverse, so the walk has two ways to go wrong that a whole-genome run does not
announce: it can report two stretches of one path as one interval, and it can
report the strand the window was read off the tig as the strand it reads along
the gref. Both put a plausible coordinate in the report, which is why they
need a case with a known answer rather than a plausibility check.

Each case here is one tig, one hit in it, and the row the report should carry.
The cases are hand-built so that every field of the answer is known in
advance, and the tool is run as a subprocess, so what is checked is the whole
path from the placement string to the written row.

Every case runs twice, once through each of the two places a placement can
come from: the GAF that `vg unitigs --gaf` writes, which every vg that has
`vg unitigs` produces, and the tig FASTA description, which carried the
placement up to vg 1.78.0. The two have to give the same report, because a
figure measured from one and quoted beside a figure measured from the other
would otherwise differ for no reason a reader could see.

One more case has no known row: a FASTA description in vg 1.79.0's layout,
which holds the region without its CIGAR. A window cannot be placed from that,
so the tool has to refuse rather than place it somewhere plausible.
"""
import argparse
import os
import subprocess
import sys
import tempfile

# The two fragments the cases are placed on. A fragment is an interval cut out
# of a source assembly, and the report carries that interval and the
# fragment's orientation within it, so a reverse fragment is needed to check
# that a window's strand on the source composes the two reversals.
SEGS = (("A#1#ctg", 1000, 1100, "gref_REF#0#chrT_1_alt", 1, "+",
         "REF#0#chrT", 5000, 5100, ">1>2"),
        ("A#1#ctg", 2000, 2100, "gref_REF#0#chrT_2_alt", 1, "-",
         "REF#0#chrT", 6000, 6100, ">3>4"))

FRAG1 = "gref_REF#0#chrT_1_alt"
FRAG2 = "gref_REF#0#chrT_2_alt"

TIG_LEN = 30
GUIDE = "gC"

# name, placement, window offset in the tig, strand the window was read from,
# the window itself, and the fields the row must carry. A placement of None is
# a tig that lies on no gref path, which `vg unitigs` writes as `*:<length>I`.
# An expectation of None means no single interval describes the window, so the
# row carries no coordinate and the tally counts it instead.
CASES = (
    # A window inside one forward segment, every column a match. This is the
    # shape nearly every tig hit has, and it fixes the arithmetic the harder
    # cases vary: fragment offset 13 is source offset 1013, forward.
    dict(name="forward segment, window spelled by the gref",
         placement=f"{FRAG1}:11-40:+:30=", offset=3, strand="+",
         window="ACGTACGTAC",
         row=dict(gref_contig=FRAG1, gref_offset="13", source_path="A#1#ctg",
                  source_start="1013", source_end="1023", source_strand="+",
                  ref_contig="REF#0#chrT", ref_start="5000",
                  ref_end="5100", snarl=">1>2", gref_match="exact"),
         label="exact"),
    # The same window on a segment that reads the gref in reverse. The window
    # was read off the tig forward, and the segment reverses it, so the window
    # reads backwards along the gref and backwards along the source. Reporting
    # the strand it was read from instead says '+' here.
    dict(name="reverse segment reverses the window's strand",
         placement=f"{FRAG1}:11-40:-:30=", offset=3, strand="+",
         window="TTGGCCAATT",
         row=dict(gref_contig=FRAG1, gref_offset="27", source_path="A#1#ctg",
                  source_start="1027", source_end="1037", source_strand="-",
                  ref_contig="REF#0#chrT", ref_start="5000",
                  ref_end="5100", snarl=">1>2", gref_match="exact"),
         label="exact"),
    # A window reaching across two stretches of one path that are 25 bases
    # apart. It is at two loci, so no interval describes it. Taking the
    # extremes regardless reports one 45 bp interval labelled `deletion`.
    dict(name="two stretches of one path with a gap between them",
         placement=f"{FRAG1}:11-25:+:15=,{FRAG1}:51-65:+:15=",
         offset=10, strand="+", window="AAACCCGGGT",
         row=None, label="window spans no single gref interval"),
    # Two stretches that join end to start describe one interval, and the
    # window has to keep its coordinate. Rejecting every placement with more
    # than one segment would drop this.
    dict(name="two stretches of one path that join end to start",
         placement=f"{FRAG1}:11-25:+:15=,{FRAG1}:26-40:+:15=",
         offset=10, strand="+", window="GGGTTTAAAC",
         row=dict(gref_contig=FRAG1, gref_offset="20", source_path="A#1#ctg",
                  source_start="1020", source_end="1030", source_strand="+",
                  ref_contig="REF#0#chrT", ref_start="5000",
                  ref_end="5100", snarl=">1>2", gref_match="exact"),
         label="exact"),
    # Two stretches of one path on opposite strands. The window reads the same
    # path both ways, so one interval would claim it reads along the path once.
    dict(name="two stretches of one path on opposite strands",
         placement=f"{FRAG1}:11-25:+:15=,{FRAG1}:26-40:-:15=",
         offset=10, strand="+", window="CCCAAATTTG",
         row=None, label="window spans no single gref interval"),
    # A window reaching across two gref paths. Its two halves are on different
    # contigs, so there is no contig to report it on.
    dict(name="two gref paths",
         placement=f"{FRAG1}:11-25:+:15=,{FRAG2}:11-25:+:15=",
         offset=10, strand="+", window="TACGATCGTA",
         row=None, label="window spans no single gref interval"),
    # One base of the footprint differs from the window. The interval is the
    # window's width, and `substitution` says the gref does not spell it, so a
    # reader does not take the coordinate for the window's own sequence.
    dict(name="one column differs from the gref",
         placement=f"{FRAG1}:11-40:+:10=1X19=", offset=5, strand="+",
         window="GATTACAGAT",
         row=dict(gref_contig=FRAG1, gref_offset="15", source_path="A#1#ctg",
                  source_start="1015", source_end="1025", source_strand="+",
                  ref_contig="REF#0#chrT", ref_start="5000",
                  ref_end="5100", snarl=">1>2", gref_match="substitution"),
         label="substitution"),
    # Three of the window's bases are on no gref column at all, so the
    # footprint is 7 bases wide where the window is 10.
    dict(name="three window bases the gref does not have",
         placement=f"{FRAG1}:11-37:+:10=3I17=", offset=5, strand="+",
         window="CATCATCATG",
         row=dict(gref_contig=FRAG1, gref_offset="15", source_path="A#1#ctg",
                  source_start="1015", source_end="1022", source_strand="+",
                  ref_contig="REF#0#chrT", ref_start="5000",
                  ref_end="5100", snarl=">1>2", gref_match="insertion"),
         label="insertion"),
    # A tig the gref cannot place. The hit is still reported, without a
    # coordinate, which is the only honest answer for sequence no gref path
    # lies under.
    dict(name="a tig on no gref path",
         placement=None, offset=5, strand="+", window="TGCATGCATG",
         row=None, label="no gref path under the tig"),
)


def write_inputs(dirname):
    """Write the segs table, the tig layer, the hits and the report.

    @return the four paths, in the order gref_report.py takes them.
    """
    segs = os.path.join(dirname, "segs.tsv")
    with open(segs, "w") as fh:
        fh.write("#" + "\t".join(
            ("source_path", "source_start", "source_end", "gref_contig",
             "level", "strand", "ref_contig", "ref_start", "ref_end",
             "top_level_snarl")) + "\n")
        for row in SEGS:
            fh.write("\t".join(str(c) for c in row) + "\n")

    tigs = os.path.join(dirname, "tigs.fa")
    gaf = os.path.join(dirname, "tigs.gaf")
    hits = os.path.join(dirname, "hits.tigs.tsv")
    report = os.path.join(dirname, "report.tsv")
    gref_hits = os.path.join(dirname, "hits.gref.tsv")
    with open(tigs, "w") as tf, open(hits, "w") as hf, \
            open(report, "w") as rf, open(gref_hits, "w") as gf, \
            open(gaf, "w") as af:
        af.write("@HD\tVN:Z:1.0\n")
        hf.write("#guide\tcontig\tstart\tstrand\twindow\tmismatches\tbulges\n")
        gf.write("#guide\tcontig\tstart\tstrand\twindow\tmismatches\tbulges\n")
        rf.write("#guide\twindow\n")
        for i, case in enumerate(CASES):
            name = f"t{i}"
            # The tool reads a tig's length and its description, never its
            # bases, so one repeated base is enough to give it a length.
            desc = case["placement"] or f"*:{TIG_LEN}I"
            tf.write(f">{name} {desc}\n" + "A" * TIG_LEN + "\n")
            # The GAF's first twelve columns describe the tig's walk, which
            # this check does not use; only the name, the length and the gr:Z
            # tag decide a placement. The values here are a plausible walk of
            # one node, so that a reader of the file sees nothing strange.
            af.write("\t".join((name, str(TIG_LEN), "0", str(TIG_LEN), "+",
                                ">1", str(TIG_LEN), "0", str(TIG_LEN),
                                str(TIG_LEN), str(TIG_LEN), "255",
                                "sp:i:1", "gr:Z:" + desc)) + "\n")
            hf.write("\t".join((GUIDE, name, str(case["offset"]),
                                case["strand"], case["window"], "0", "0"))
                     + "\n")
            rf.write(f"{GUIDE}\t{case['window']}\n")
    return report, gref_hits, segs, tigs, hits, gaf


def run(tool, dirname, source):
    """Run gref_report.py over the written cases, reading placements from one
    of the two files that can carry them.

    @param source "--tigs-gaf" for the GAF, "--tigs" for the FASTA.
    @return the rows it wrote, keyed by window, and its stderr.
    """
    report, gref_hits, segs, tigs, hits, gaf = write_inputs(dirname)
    out = os.path.join(dirname, "placed.tsv")
    proc = subprocess.run(
        [sys.executable, "-I", tool, "--report", report,
         "--gref-hits", gref_hits, "--segs", segs,
         source, gaf if source == "--tigs-gaf" else tigs,
         "--tigs-hits", hits, "-o", out],
        capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"FAIL: {tool} {source} exited {proc.returncode}\n"
                 f"{proc.stderr}")
    rows = {}
    with open(out) as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.setdefault(f[hdr.index("window")], []).append(
                dict(zip(hdr, f)))
    return rows, proc.stderr


def check(rows, stderr):
    """Compare each case against its known answer.

    @return the number of cases that came out wrong.
    """
    bad = 0
    for case in CASES:
        got = rows.get(case["window"])
        if got is None or len(got) != 1:
            print(f"  FAIL {case['name']}: {len(got or [])} rows, expected 1")
            bad += 1
            continue
        got = got[0]
        want = case["row"]
        if want is None:
            # A window with no single footprint keeps its row, so that the
            # hit is still reported, with every placement field a dot.
            wrong = [(c, got[c]) for c in
                     ("gref_contig", "gref_offset", "source_path",
                      "source_start", "source_end", "source_strand",
                      "ref_contig", "ref_start", "ref_end", "snarl",
                      "gref_match") if got[c] != "."]
            if got["placements"] != "0":
                wrong.append(("placements", got["placements"]))
        else:
            wrong = [(c, f"{got[c]} != {v}") for c, v in want.items()
                     if got[c] != v]
            if got["placements"] != "1":
                wrong.append(("placements", got["placements"]))
        if got["layer"] != "tig":
            wrong.append(("layer", got["layer"]))
        if wrong:
            print(f"  FAIL {case['name']}:")
            for col, saw in wrong:
                print(f"         {col}: {saw}")
            bad += 1
        else:
            print(f"  ok   {case['name']}")

    # The tally on stderr is the only report of a window that got no
    # coordinate, so a run that silently stopped counting them would look like
    # a run with nothing to count.
    for label in sorted({c["label"] for c in CASES}):
        want = sum(1 for c in CASES if c["label"] == label)
        line = f"{want:>8,}  {label}"
        if line not in stderr:
            print(f"  FAIL tally: expected '{line.strip()}'")
            bad += 1
        else:
            print(f"  ok   tally {want} {label}")
    return bad


def check_refusal(tool, dirname):
    """Check that a placement with no CIGAR is refused, not placed.

    vg 1.79.0 writes the region alone in the tig FASTA description. The CIGAR
    is what turns a tig offset into a gref offset, so placing a window without
    one would mean assuming the tig spells what the gref spells, which is what
    a junction tig exists to contradict. The run has to stop and say where the
    CIGAR went.

    @return 1 if the tool did the wrong thing, 0 otherwise.
    """
    fasta = os.path.join(dirname, "regions.fa")
    with open(fasta, "w") as fh:
        fh.write(f">t0 {FRAG1}:11-40:+\n" + "A" * TIG_LEN + "\n")
    report, gref_hits, segs, _tigs, hits, _gaf = write_inputs(dirname)
    proc = subprocess.run(
        [sys.executable, "-I", tool, "--report", report,
         "--gref-hits", gref_hits, "--segs", segs,
         "--tigs", fasta, "--tigs-hits", hits, "-o",
         os.path.join(dirname, "refused.tsv")],
        capture_output=True, text=True)
    text = proc.stdout + proc.stderr
    if proc.returncode == 0:
        print("  FAIL a placement with no CIGAR was accepted")
        return 1
    if "--tigs-gaf" not in text:
        print("  FAIL the refusal does not say to pass --tigs-gaf:")
        print(f"         {text.strip()[:200]}")
        return 1
    print("  ok   a placement with no CIGAR is refused, and says where the "
          "CIGAR is")
    return 0


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--gref-report",
                    default=os.path.join(here, "gref_report.py"),
                    help="the gref_report.py to check")
    args = ap.parse_args()
    bad = 0
    written = {}
    for source in ("--tigs-gaf", "--tigs"):
        print(f"== {len(CASES)} tig placement cases through "
              f"{args.gref_report} {source}")
        with tempfile.TemporaryDirectory() as dirname:
            rows, stderr = run(args.gref_report, dirname, source)
            bad += check(rows, stderr)
            written[source] = rows
        print()

    # The GAF and the FASTA describe one run's placements, so a report built
    # from either has to be the same report.
    if written["--tigs-gaf"] != written["--tigs"]:
        print("  FAIL the GAF and the FASTA gave different reports")
        bad += 1
    else:
        print("  ok   the GAF and the FASTA give the same report")

    with tempfile.TemporaryDirectory() as dirname:
        bad += check_refusal(args.gref_report, dirname)

    if bad:
        sys.exit(f"\n{bad} case(s) wrong")
    print(f"\nAll {len(CASES)} tig placement cases pass through both "
          f"readers.")


if __name__ == "__main__":
    main()
