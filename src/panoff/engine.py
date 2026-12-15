#!/usr/bin/env python3
"""
Run any linear off-target engine over the reduced layers.

The reduction is engine-agnostic by construction. It turns a pangenome graph
into FASTA, and from there the search is a pure function of (FASTA, guide
panel, PAM, mismatch budget). Everything downstream of the scan reads only the
canonical hit table below, so a better engine drops in without touching the
graph side, and an engine gains pangenome coverage while reading only FASTA.

What an engine has to produce is this canonical hit table, which is already
what locus.py, novelty.py and gref_report.py consume:

    guide   contig   start   strand   window   mismatches   [bulges]

  contig      the layer FASTA record the hit was found in
  start       0-based offset of the window in that record, forward strand
  strand      which strand the protospacer+PAM was read from
  window      the matched bases, as read on `strand`
  mismatches  substitutions against the guide
  bulges      optional; 0 when the engine is mismatch-only

An adapter is therefore three small jobs: write the panel in the engine's
input format, build its command line, and map its output onto those columns.
Two kinds of adapter exist here:

  * a Python class, for an engine needing real logic (`scan`, `cas-offinder`);
  * `--engine external`, which takes a command template and a column map on
    the command line, so wiring up a new engine needs no code at all.

An engine that finds bulges needs wider junction contexts than a
mismatch-only one. A window turns up in the edge layer only when the layer
carried enough sequence either side of the junction, and a bulge of b bases
widens the window by b. The layers in this work were built with --slop 22,
which is exactly the mismatch-only requirement. Pointing a bulge-capable
engine at them loses junction windows near the ends of each context, and
loses them quietly. So every adapter declares the slop it needs, and the
driver stops when the layers were built narrower than that.
"""
import argparse
import atexit
import gzip
import os
import resource
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))

_RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

CANON = ["guide", "contig", "start", "strand", "window", "mismatches",
         "bulges"]


def revcomp(s):
    return s.translate(_RC)[::-1]


def read_panel(path):
    """[(id, spacer)] from a two-column panel file, '#' comments skipped.

    A line of one field is a bare spacer, and takes `g<n>` for its position in
    the panel. That name is scan.py's, and has to stay scan.py's. A guide id is
    half of the comparison key, so calling the same spacer `g0` on one arm and
    `g000` on another leaves the two arms with no target in common. Nothing
    reports an error, because each arm is consistent with itself: recall simply
    comes out at zero.
    """
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#":
                continue
            f = line.split()
            out.append((f[0], f[1].upper()) if len(f) > 1
                       else (f"g{len(out)}", f[0].upper()))
    return out


def fill_windows(fastas, want):
    """Fill in the bases for hits whose engine reported no window.

    `want` maps (contig, start, length) to None, and each value comes back as
    the forward-strand bases at that position.

    The layers are read once through, keeping only the slices asked for. A
    whole-genome edge layer runs to several Gbp, which rules out holding it in
    memory or building an index over it, while the requests number in the
    thousands.
    """
    by_contig = {}
    for contig, start, length in want:
        by_contig.setdefault(contig, []).append((start, length))
    for path in fastas:
        name, chunks = None, []
        wanted = None

        def flush():
            if name is None or wanted is None:
                return
            seq = "".join(chunks)
            for start, length in wanted:
                want[(name, start, length)] = seq[start:start + length]

        op = open
        if path.endswith(".gz"):
            import gzip
            op = gzip.open
        with op(path, "rt") as fh:
            for line in fh:
                if line[0] == ">":
                    flush()
                    name = line[1:].rstrip("\n").split()[0]
                    wanted = by_contig.get(name)
                    chunks = []
                elif wanted is not None:
                    chunks.append(line.rstrip("\n"))
            flush()
    return want


class Engine:
    """What the driver needs from an off-target engine.

    A subclass writes the guide panel in its engine's input format, builds its
    command line, and maps its output onto the canonical columns.

    `slop_needed` returns the junction context the layers must carry for this
    engine's results to be complete, in bases either side of a junction.
    """

    name = "abstract"
    reports_window = True

    def slop_needed(self, opts):
        return 22 + max(opts.bulges, 0)

    def write_guides(self, panel, path, opts):
        with open(path, "w") as fh:
            for gid, spacer in panel:
                fh.write(f"{gid}\t{spacer}\n")

    def command(self, fasta, guides, out, opts):
        raise NotImplementedError

    def normalize(self, raw, panel, opts):
        """Yield canonical rows from the engine's own output file."""
        raise NotImplementedError


class ScanEngine(Engine):
    """The reference implementation in this directory.

    scan.py already writes the canonical table, so this adapter only has to
    name its command line. Keeping it means the interface is exercised by the
    engine that produced every other measurement in this work, and a change
    that breaks the interface shows up against known-good results.
    """

    name = "scan"
    reports_window = True

    def command(self, fasta, guides, out, opts):
        return [sys.executable, "-I", os.path.join(HERE, "scan.py"),
                fasta, "--guides", guides, "--pam", opts.pam,
                "--max-mm", str(opts.max_mm), "-o", out]

    def normalize(self, raw, panel, opts):
        with open(raw) as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                yield f[0], f[1], int(f[2]), f[3], f[4], int(f[5]), 0


class CasOffinderEngine(Engine):
    """Cas-OFFinder, with the conventions of release 2.4.1.

    Its input file holds three blocks. First the path of one FASTA file. Then
    the pattern: Ns for the protospacer, followed by the PAM. Then one line
    per guide, giving the spacer padded with Ns to the length of the pattern,
    the mismatch budget, and the id of the guide.

    Its output is a TSV with one hit per line. The columns are the query, the
    whole header line of the record, the 0-based forward-strand offset of the
    window, the window as read on its strand with mismatches in lowercase,
    the strand, the mismatch count and the id of the guide.

    Cas-OFFinder accepts more bases at the PAM than the engine contract does,
    so `normalize` drops the hits that the contract excludes.

    It reads only plain FASTA and 2bit. Given anything else, such as a
    gzipped layer, an empty file, or one whose first byte is not '>', it
    writes no output and still exits 0, which is why `write_guides`
    decompresses a gzipped layer and why the driver treats no output as fatal.

    @pre Cas-OFFinder is on PATH.
    """

    name = "cas-offinder"
    reports_window = True
    # The decompressed copy of a gzipped layer, removed once its hits are read
    _unzipped = None

    def write_guides(self, panel, path, opts):
        pattern = "N" * len(panel[0][1]) + opts.pam
        # Resolve symlinks first. Cas-OFFinder opens the target of a symlink
        # as written, so it would look for a relative target from its working
        # directory.
        fasta = os.path.realpath(opts._fasta)
        # Decompress a gzipped layer beside the guide file. Cas-OFFinder reads
        # only plain FASTA and 2bit. It skips any other file, exits 0 and
        # writes no output.
        if fasta.endswith(".gz"):
            fasta = os.path.join(os.path.dirname(path), "layer.fa")
            with gzip.open(opts._fasta, "rb") as src, \
                    open(fasta, "wb") as dst:
                shutil.copyfileobj(src, dst)
            self._unzipped = fasta
        with open(path, "w") as fh:
            fh.write(f"{fasta}\n{pattern}\n")
            # Name each guide in a third field. Cas-OFFinder prints it as
            # column 7, so two guides with the same spacer keep their own ids.
            for gid, spacer in panel:
                fh.write(f"{spacer}{'N' * len(opts.pam)} {opts.max_mm} "
                         f"{gid}\n")

    def command(self, fasta, guides, out, opts):
        return ["cas-offinder", guides, opts.device, out]

    def normalize(self, raw, panel, opts):
        spacer_len = len(panel[0][1])
        win = spacer_len + len(opts.pam)
        dropped = 0
        with open(raw) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 7:
                    continue
                window = f[3].upper()
                # Drop the hits that the engine contract excludes. In the
                # contract, a base outside ACGT fails every PAM position, and
                # every window lies inside its record. Cas-OFFinder accepts
                # any base at a PAM position written N. At a position written
                # R, Y or another code for two or three bases, it accepts any
                # base outside ACGT. It also reports minus-strand windows that
                # run past the end of the last record of a file, and prints a
                # space for each missing base.
                if (len(window) != win or not window.isalpha()
                        or any(c not in "ACGT" for c in window[spacer_len:])):
                    dropped += 1
                    continue
                # Write a base outside ACGT as N, as scan.py does.
                window = "".join(c if c in "ACGT" else "N" for c in window)
                # Keep the first word of the header line, which is the contig
                # name that scan.py reports. Cas-OFFinder prints the whole line.
                yield (f[6], f[1].split()[0], int(f[2]), f[4], window,
                       int(f[5]), 0)
        if dropped:
            sys.stderr.write(f"[engine] cas-offinder: dropped {dropped} hits "
                             "with a base outside ACGT in the PAM or a "
                             "window past the end of a record\n")
        if self._unzipped:
            os.remove(self._unzipped)
            self._unzipped = None


class ExternalEngine(Engine):
    """Any engine, wired up with a command template and a column map.

    This is the no-code path. `--command` is a shell template in which
    {fasta}, {guides}, {out}, {pam}, {max_mm} and {bulges} are substituted,
    and `--map` names which 1-based column of the engine's output holds each
    canonical field, as in

        --map guide=1,contig=2,start=3,strand=5,mismatches=6,window=4

    A field left out of the map is derived where that is possible: `window`
    is read back from the layer FASTA, `bulges` defaults to 0. `--start-base`
    converts a 1-based engine into our 0-based column.
    """

    name = "external"

    def __init__(self, template, colmap, start_base, delim, skip):
        self.template = template
        self.colmap = colmap
        self.start_base = start_base
        self.delim = delim
        self.skip = skip
        self.reports_window = "window" in colmap

    def command(self, fasta, guides, out, opts):
        return shlex.split(self.template.format(
            fasta=shlex.quote(fasta), guides=shlex.quote(guides),
            out=shlex.quote(out), pam=opts.pam, max_mm=opts.max_mm,
            bulges=opts.bulges))

    def normalize(self, raw, panel, opts):
        m = self.colmap
        with open(raw) as fh:
            for i, line in enumerate(fh):
                if i < self.skip or not line.strip() or line[0] == "#":
                    continue
                f = line.rstrip("\n").split(self.delim)
                start = int(f[m["start"] - 1]) - self.start_base
                yield (f[m["guide"] - 1], f[m["contig"] - 1], start,
                       f[m["strand"] - 1] if "strand" in m else "+",
                       f[m["window"] - 1].upper() if "window" in m else None,
                       int(f[m["mismatches"] - 1]) if "mismatches" in m else 0,
                       int(f[m["bulges"] - 1]) if "bulges" in m else 0)


BUILTIN = {e.name: e for e in (ScanEngine(), CasOffinderEngine())}


def build_engine(args):
    if args.engine == "external":
        if not args.command:
            sys.exit("--engine external needs --command")
        colmap = {}
        for part in (args.map or "").split(","):
            if not part.strip():
                continue
            k, _, v = part.partition("=")
            colmap[k.strip()] = int(v)
        for req in ("guide", "contig", "start"):
            if req not in colmap:
                sys.exit(f"--map must name a column for '{req}'")
        return ExternalEngine(args.command, colmap, args.start_base,
                              "\t" if args.delim == "tab" else args.delim,
                              args.skip)
    if args.engine not in BUILTIN:
        sys.exit(f"unknown engine '{args.engine}'; have: "
                 f"{', '.join(sorted(BUILTIN))}, external")
    return BUILTIN[args.engine]


def main():
    ap = argparse.ArgumentParser(
        description="run a linear off-target engine over the reduced layers")
    ap.add_argument("--engine", default="scan",
                    help="scan, cas-offinder, or external")
    ap.add_argument("--layer", action="append", default=[], metavar="FASTA",
                    help="a reduced layer; repeatable")
    ap.add_argument("--guides", help="panel: id<TAB>spacer")
    ap.add_argument("--pam", default="NGG")
    ap.add_argument("--max-mm", type=int, default=4)
    ap.add_argument("--bulges", type=int, default=0,
                    help="bulge size the engine is being asked to find; "
                         "raises the slop the layers must carry")
    ap.add_argument("--layer-slop", type=int, default=22,
                    help="slop the layers were actually built with "
                         "(layers.py --slop)")
    ap.add_argument("--allow-short-slop", action="store_true",
                    help="run even though the layers carry less context than "
                         "the engine needs; junction hits may be missed")
    ap.add_argument("--device", default="G",
                    help="cas-offinder device: C, G or A")
    ap.add_argument("--command", default=None,
                    help="external: template with {fasta} {guides} {out}")
    ap.add_argument("--map", default=None,
                    help="external: canonical=column, comma separated")
    ap.add_argument("--start-base", type=int, default=0,
                    help="external: 1 if the engine's positions are 1-based")
    ap.add_argument("--delim", default="tab")
    ap.add_argument("--skip", type=int, default=0,
                    help="external: header lines to skip")
    ap.add_argument("--tmpdir", default=None, metavar="DIR",
                    help="where to put the run's scratch directory "
                         "[$TMPDIR, else the system temp directory]")
    ap.add_argument("--keep-raw", default=None, metavar="DIR",
                    help="keep each engine's own output here")
    ap.add_argument("-o", "--out")
    ap.add_argument("--list-engines", action="store_true")
    args = ap.parse_args()

    # --list-engines asks about the interface, not about a run, so it answers
    # before the inputs a run needs are checked for.
    if args.list_engines:
        for n in sorted(BUILTIN):
            print(n)
        print("external")
        return
    for need_arg in ("guides", "out"):
        if not getattr(args, need_arg):
            sys.exit(f"--{need_arg} is required to run an engine")
    if not args.layer:
        sys.exit("need at least one --layer")

    engine = build_engine(args)
    panel = read_panel(args.guides)
    if not panel:
        sys.exit(f"no guides in {args.guides}")

    need = engine.slop_needed(args)
    if args.layer_slop < need and not args.allow_short_slop:
        sys.exit(f"FATAL: {engine.name} with bulges={args.bulges} needs "
                 f"layers built with --slop {need}, but --layer-slop says "
                 f"{args.layer_slop}. A junction window wider than the "
                 f"context cannot be found at all, so this would under-report "
                 f"silently. Rebuild the layers with 'layers.py --slop "
                 f"{need}', or pass --allow-short-slop to accept the gap.")

    # --tmpdir, else TMPDIR, else the system temp directory. Writing beside
    # this script instead would stop the tool running from a read-only
    # install, which is what a container image and a shared cluster module
    # both are. A cluster that wants scratch on a node-local disk sets TMPDIR
    # to it already.
    tmp = tempfile.mkdtemp(prefix="_tmp_engine.", dir=args.tmpdir)
    # Remove the scratch however the run ends, a FATAL included. A whole-
    # genome sweep is one run per layer, and a decompressed copy of a layer
    # is as big as the layer. --keep-raw is how to keep an engine's own
    # output for inspection.
    atexit.register(shutil.rmtree, tmp, True)
    guides_path = os.path.join(tmp, "guides.in")

    # An engine that reports the matched bases has each hit written as it
    # arrives. One that does not needs every hit in hand before any can be
    # written, since the windows have to be read back from the layers, and a
    # row costs about 340 bytes in a list: chr20's gref layer alone is 1.2 M
    # hits and 400 MiB, and a whole genome is tens of millions.
    stream = engine.reports_window
    rows = []
    n_hit = 0
    # The table is renamed into place once every layer has been read, so a run
    # that stops part way leaves nothing a later step could take for a
    # complete result.
    part = args.out + ".part"
    done = False
    out = open(part, "w")
    try:
        out.write("#" + "\t".join(CANON) + "\n")
        for fasta in args.layer:
            args._fasta = fasta
            engine.write_guides(panel, guides_path, args)
            raw = (os.path.join(args.keep_raw,
                                os.path.basename(fasta)
                                + f".{engine.name}.raw")
                   if args.keep_raw else os.path.join(tmp, "raw"))
            if args.keep_raw:
                os.makedirs(args.keep_raw, exist_ok=True)
            cmd = engine.command(fasta, guides_path, raw, args)
            sys.stderr.write(f"[engine] {engine.name}: {' '.join(cmd)}\n")
            # Every layer writes to the same `raw` path, so a layer whose
            # engine exits 0 without writing anything would be read the hits
            # of the layer before it. Cas-OFFinder does exactly that for a
            # file it cannot parse, and an engine wired up through --command
            # may do it for any reason.
            if os.path.exists(raw):
                os.remove(raw)
            # How many cores the engine used, measured rather than assumed.
            # Every speedup quoted against a brute-force scan divides that
            # scan's core-hours by this run's seconds, so the two are
            # comparable only if this run had the cores the other was charged
            # for. Nothing here asks an engine for a thread count, and an
            # engine is free to take all of them, so the ratio of CPU time to
            # elapsed time is the only record of what it took.
            before = resource.getrusage(resource.RUSAGE_CHILDREN)
            clock = time.monotonic()
            r = subprocess.run(cmd)
            wall = time.monotonic() - clock
            after = resource.getrusage(resource.RUSAGE_CHILDREN)
            cpu = ((after.ru_utime - before.ru_utime)
                   + (after.ru_stime - before.ru_stime))
            sys.stderr.write(
                f"[engine] {engine.name} on {os.path.basename(fasta)}: "
                f"{wall:.2f} s elapsed, {cpu:.2f} s of CPU"
                + (f", {cpu / wall:.2f} cores\n" if wall > 0 else "\n"))
            if r.returncode != 0:
                sys.exit(f"FATAL: {engine.name} exited {r.returncode} on "
                         f"{fasta}")
            if not os.path.exists(raw):
                sys.exit(f"FATAL: {engine.name} exited 0 and wrote no output "
                         f"for {fasta}. An engine that cannot read a layer "
                         f"can end that way, so check that the layer is in a "
                         f"form it accepts.")
            n0 = n_hit
            for row in engine.normalize(raw, panel, args):
                n_hit += 1
                if stream:
                    out.write("\t".join(str(x) for x in row) + "\n")
                else:
                    rows.append(row)
            sys.stderr.write(f"[engine] {fasta}: {n_hit - n0:,} hits\n")

        # An engine that does not echo the matched bases still has to produce
        # the `window` column, because that is what the novelty and gref joins
        # key on.
        spacers = dict(panel)
        want = {}
        for row in rows:
            if row[4] is None:
                length = len(spacers.get(row[0], "N" * 20)) + len(args.pam)
                want[(row[1], row[2], length)] = None
        if want:
            sys.stderr.write(f"[engine] reading {len(want):,} windows back "
                             f"from the layers ({engine.name} does not report "
                             f"them)\n")
            fill_windows(args.layer, want)
        for row in rows:
            if row[4] is None:
                length = len(spacers.get(row[0], "N" * 20)) + len(args.pam)
                seq = want.get((row[1], row[2], length))
                if not seq:
                    sys.exit(f"FATAL: could not read {row[1]}:{row[2]} back "
                             f"from the layers to recover its window. The "
                             f"hits and the layer FASTAs must be the same "
                             f"files.")
                row = (row[:4] + (seq if row[3] == "+" else revcomp(seq),)
                       + row[5:])
            out.write("\t".join(str(x) for x in row) + "\n")
        done = True
    finally:
        out.close()
        if not done and os.path.exists(part):
            os.remove(part)
    os.replace(part, args.out)
    sys.stderr.write(f"[engine] wrote {n_hit:,} hits to {args.out}\n")


if __name__ == "__main__":
    main()
