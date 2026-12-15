#!/usr/bin/env python3
"""
Build the task list for truth.sbatch: one line per array task.

Output columns: label, kind, arg, expect_bp
  kind=fasta      arg is a local assembly FASTA, scanned directly
  kind=url        arg is an http/ftp assembly URL, streamed through the scanner
                  without ever landing on disk
  kind=sample     arg is a sample name; `vg paths -F -S <sample>` streams both
                  its haplotypes out of the graph
  kind=happrefix  arg is a PanSN prefix like 'HG00438#1#'; `vg paths -F -Q`
                  streams exactly one haplotype, so graph and assembly shards
                  carry matching labels and can be compared one to one

The Minigraph-Cactus input seqfile is the ideal manifest for the assembly arm:
it is the exact set of assemblies the graph was built from, so the sample sets
cannot drift. For HPRC v1.1 that is

  <graph release directory>/hprc-v1.1-mc.seqfile

90 lines: GRCh38, CHM13, and 88 haplotypes labelled 'SAMPLE.1' / 'SAMPLE.2',
which map onto the graph's PanSN 'SAMPLE#1#' / 'SAMPLE#2#'.

A seqfile writes a path bare or as a file:// URL, and names some assemblies in
an object store that no producer here can read. A bare path and a file:// URL
both become a path; an object store is fatal, and --substitute names the local
copy to use instead. The '_MINIGRAPH_' line is skipped, because it names the
minigraph GFA's own sequence and belongs to no sample. HPRC v2.1 exercises all
four forms: 465 lines, of which 462 are haplotypes.

expect_bp is 0 (unchecked) unless --path-stats is given, in which case it is
the exact sequence length the graph holds for that sample, and the scanner
fails the task if the stream delivers anything else. That guard matters for
kind=sample: a producer that dies mid-pipe is indistinguishable from a clean
EOF, and would otherwise yield a silently partial truth set.

Two arms, deliberately separate, because they answer different questions:

  kind=sample -> truth from the GRAPH's own haplotype paths.
                 Compared against the stack this measures the REDUCTION
                 (what this project built). Expect 100.000%.
  kind=fasta  -> truth from the ORIGINAL assemblies.
                 Compared against the graph truth this measures CONSTRUCTION
                 LOSS -- sequence the graph clipped and therefore cannot
                 contain. Expect well under 100%, and that is not a defect of
                 the reduction.

Run both. Reporting only the second conflates the two and makes the number
uninterpretable.
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

# Seqfile labels that name sequence rather than an assembly. Minigraph-Cactus
# writes `_MINIGRAPH_` for the sequence of the minigraph GFA itself, so that
# the GFA can be traced back to bases. It belongs to no sample, and an arm
# that took it for a haplotype would scan it and file its hits under a sample
# name that the other arm has nothing to match.
NOT_AN_ASSEMBLY = {"_MINIGRAPH_"}

# Object-store schemes. No producer in truth.sbatch can read one: curl handles
# http and ftp, and everything else has to be a path on the node.
OBJECT_STORE = ("s3://", "gs://", "az://")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", help="CSV with sample_id,haplotype,<path>")
    ap.add_argument("--path-col", default="assembly_new")
    ap.add_argument("--samples", help="file of sample names, one per line")
    ap.add_argument("--seqfile", help="Minigraph-Cactus seqfile: "
                                      "'label<TAB>path-or-url' per line")
    ap.add_argument("--graph", action="store_true",
                    help="with --seqfile: emit the GRAPH arm instead of the "
                         "assembly arm, one task per haplotype, labels "
                         "matched to the seqfile's")
    ap.add_argument("--path-stats", default=None,
                    help="release path-stats.tsv, for exact expect_bp")
    ap.add_argument("--restrict-to", default=None,
                    help="only emit samples listed in this file")
    ap.add_argument("--substitute", default=None,
                    help="'label<TAB>path' lines replacing a seqfile path "
                         "with a local copy, for assemblies the seqfile names "
                         "in an object store")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    if sum(map(bool, (args.manifest, args.samples, args.seqfile))) != 1:
        sys.exit("give exactly one of --manifest, --seqfile, or --samples")

    keep = None
    if args.restrict_to:
        keep = {l.split()[0] for l in open(args.restrict_to) if l.strip()}

    # A substitution names the local copy of an assembly whose seqfile entry
    # points into an object store. The label has to be the seqfile's, since
    # that is what both arms key a shard on, so a label that matches nothing
    # is a typo that would otherwise leave the original path in place.
    subs = {}
    if args.substitute:
        with open(args.substitute) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.split("\t")
                if len(f) < 2:
                    sys.exit(f"FATAL: {args.substitute}: {line!r} is not "
                             f"'label<TAB>path'")
                subs[f[0]] = f[1]

    # keyed both by sample ('HG00438', for -S) and by PanSN haplotype prefix
    # ('HG00438#1#', for -Q), so either selection gets its length guard
    bp = defaultdict(int)
    if args.path_stats:
        with open(args.path_stats) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                n = int(f[2])
                parts = f[1].split("#")
                bp[parts[0]] += n
                if len(parts) >= 2:
                    bp[f"{parts[0]}#{parts[1]}#"] += n

    rows = []
    unreachable, seqfile_labels = [], set()
    if args.seqfile:
        for line in open(args.seqfile):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 2:
                continue
            label, src = f[0], f[1]
            if label in NOT_AN_ASSEMBLY:
                continue
            # Recorded before --restrict-to filters, so that an unused
            # substitution is reported only when no line carries its label at
            # all. A label the restriction leaves out was still spelled right.
            seqfile_labels.add(label)
            samp = label.rsplit(".", 1)[0]
            if keep is not None and samp not in keep:
                continue
            src = subs.get(label, src)
            # A seqfile path is either bare or a file:// URL, and both name a
            # file on the node. The scanner opens a path, so the scheme goes.
            if src.startswith("file://"):
                src = src[len("file://"):]
            if args.graph:
                # 'HG00438.1' -> PanSN prefix 'HG00438#1#'; a bare label
                # (GRCh38, CHM13) has no haplotype, so select by sample
                if "." in label:
                    s, h = label.rsplit(".", 1)
                    pre = f"{s}#{h}#"
                    rows.append((label, "happrefix", pre, bp.get(pre, 0)))
                else:
                    rows.append((label, "sample", label, bp.get(label, 0)))
            else:
                if src.startswith(OBJECT_STORE):
                    # Collected rather than raised on, so that one run names
                    # every assembly needing a --substitute line. Failing
                    # here costs a second; the same path reaches a compute
                    # node as a task that dies after the array is submitted.
                    unreachable.append((label, src))
                    continue
                kind = ("url" if src.startswith(("http://", "https://",
                                                 "ftp://", "ftps://"))
                        else "fasta")
                rows.append((label, kind, src, 0))
    elif args.manifest:
        with open(args.manifest, newline="") as fh:
            for r in csv.DictReader(fh):
                s = r["sample_id"].strip()
                if keep is not None and s not in keep:
                    continue
                h = r["haplotype"].strip()
                rows.append((f"{s}.{h}", "fasta", r[args.path_col].strip(), 0))
    else:
        for line in open(args.samples):
            s = line.split()[0] if line.strip() else None
            if not s or s.startswith("#"):
                continue
            if keep is not None and s not in keep:
                continue
            rows.append((s, "sample", s, bp.get(s, 0)))

    # Checked before the object-store refusal below, because a misspelled
    # label is the usual reason a path went unsubstituted, and reporting the
    # unreachable path first sends the reader to add a line they already have.
    unknown = sorted(set(subs) - seqfile_labels)
    if unknown:
        sys.exit(f"FATAL: {len(unknown)} --substitute label(s) name no line "
                 f"of {args.seqfile}: {', '.join(unknown)}. A label has to be "
                 f"the seqfile's, or the substitution is silently ignored and "
                 f"the original path stands.")

    if unreachable:
        lines = "\n".join(f"  {label}\t{src}" for label, src in unreachable)
        sys.exit(f"FATAL: {len(unreachable)} assembly path(s) are in an "
                 f"object store, which no producer in truth.sbatch can "
                 f"read:\n{lines}\nGive --substitute a 'label<TAB>path' line "
                 f"for each, naming a local copy. Check that the copy is the "
                 f"same assembly the graph was built from: a same-named file "
                 f"from another release makes the two arms disagree about "
                 f"sequence and reports it as construction loss.")

    missing = [label for label, kind, src, _n in rows
               if kind == "fasta" and not os.access(src, os.R_OK)]
    if missing:
        sys.stderr.write(f"[tasks] WARNING: {len(missing)} of "
                         f"{len(rows)} path(s) are not readable from here, "
                         f"e.g. {missing[0]}. That is expected if the compute "
                         f"nodes mount them and this host does not.\n")

    if not rows:
        sys.exit("no tasks produced -- check --restrict-to and the manifest")

    with open(args.out, "w") as fh:
        for label, kind, arg, n in rows:
            fh.write(f"{label}\t{kind}\t{arg}\t{n}\n")

    nbp = sum(r[3] for r in rows)
    sys.stderr.write(f"[tasks] {len(rows)} tasks -> {args.out}\n")
    if nbp:
        sys.stderr.write(f"[tasks] {nbp:,} bp total to scan "
                         f"({nbp / 9.56e6 / 3600:.1f} core-hours at the "
                         f"measured 9.56 Mbp/s)\n")
    sys.stderr.write(f"[tasks] submit with:  sbatch --array=1-{len(rows)}%20 "
                     f"truth.sbatch\n")


if __name__ == "__main__":
    main()
