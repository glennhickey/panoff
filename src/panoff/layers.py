#!/usr/bin/env python3
"""
Both non-reference layers from one GFA stream: node runs and edge contexts.

This supersedes make_context.py + layer3_edges.py. Those needed the gref cover
(to get fragments) and materialised haplotype FASTAs (to get flanks), neither of
which is affordable genome-wide. Everything here comes out of the GFA walks, so
the whole stack is: GRCh38 FASTA + runs + edge contexts.

Completeness is structural, not empirical, and it rests on one premise about
the graph: the reference walk visits each node at most once. Granted that,
every K bp window of every haplotype path either

  (a) lies inside a single node, or spans only reference adjacencies -- then it
      is inside the reference FASTA (reference nodes) or inside one run (a
      maximal stretch of consecutive non-reference nodes, emitted whole); or
  (b) spans a non-reference adjacency -- then it has at most K-1 bp on each
      side of that junction, so it is a substring of the 2*(K-1) bp context
      emitted for the junction.

"Substring" holds up to reverse complement: a haplotype that walks a node
backwards spells the reverse complement of what the record holds, and the scan
reads both strands.

The premise is what makes case (a) work. A window that spans only reference
adjacencies is inside the reference FASTA because the reference takes those
adjacencies one after another along its own walk. A reference that visits a
node twice can hold two adjacencies it never takes in a row, and a window
crossing both is in neither layer: both adjacencies are reference adjacencies,
so no context is emitted, and both nodes are reference nodes, so no run is
either. This script compares reference steps against reference nodes and warns
when they differ, which is when that case can arise.

Runs are emitted with NO flank: their boundary windows are case (b), which is
the edge layer's job. That is what keeps this from re-deriving the cover.

Measured on HPRC chrY and chr22 (see README): identical recall to the
gref+node-context+edge stack, which was 100.000% against all-paths ground
truth.
"""
import argparse
import atexit
import gzip
import os
import re
import sys

_T = str.maketrans("ACGTacgt", "TGCAtgca")

# Adjacency codes pack (id, is_rev) pairs into one int: cheaper than a 4-tuple
# by ~2x in a set, which is what decides whether chr1 fits alongside its
# siblings. 28 bits per side covers any id below 2^27.
_SHIFT = 28
_MAX_ID = (1 << (_SHIFT - 1)) - 1

# Reference anchors pack a contig index and a bp offset into one int.
_POS_BITS = 40
_POS_MASK = (1 << _POS_BITS) - 1


def revcomp(s):
    return s.translate(_T)[::-1]


def parse_walk(walk):
    """'>12<13' -> [(12, False), (13, True)]"""
    steps = []
    i = 0
    n = len(walk)
    while i < n:
        c = walk[i]
        if c not in "><":
            raise ValueError(f"bad walk at {i}: {walk[:40]}")
        j = i + 1
        while j < n and walk[j] not in "><":
            j += 1
        steps.append((int(walk[i + 1:j]), c == "<"))
        i = j
    return steps


def parse_p_path(path):
    """'12+,13-' -> [(12, False), (13, True)]. A GBZ converted by vg view -g
    puts every path on a P line; a .vg puts haplotypes on W lines."""
    return [(int(t[:-1]), t[-1] == "-") for t in path.split(",")]


def sample_of(line):
    """Sample name of a W or P line, without touching the walk."""
    name = line.split("\t", 2)[1]
    if line[0] == "W":
        return name
    i = name.find("#")
    return name if i < 0 else name[:i]


# A path the graph holds only part of carries its subrange in its name, as
# [start-end] or [start] at the end. A W line states the same thing in its
# SeqStart field instead, where `*` means the start is unknown.
SUBRANGE = re.compile(r"^(.*)\[(\d+)(?:-\d+)?\]$")


def locus_of(line):
    """PanSN name of a W or P line, and the offset along it the walk starts at.

    A W line keeps sample, haplotype, contig and SeqStart in separate fields;
    a P line carries the assembled name, with any subrange inside it.

    The offset matters because the reference offsets this script reports are
    offsets along the contig, not along the walk. A clipped reference path
    starts partway into its contig -- CHM13 in an HPRC graph comes in dozens
    of fragments -- and reading its walk as if it started at 0 reports every
    anchor on it short by however much was cut off the front. An unknown
    SeqStart is read as 0, which is the best the line supports.
    """
    if line[0] == "W":
        f = line.split("\t", 6)
        start = f[4]
        return f"{f[1]}#{f[2]}#{f[3]}", int(start) if start.isdigit() else 0
    name = line.split("\t", 2)[1]
    m = SUBRANGE.match(name)
    return (m.group(1), int(m.group(2))) if m else (name, 0)


def steps_of(line):
    if line[0] == "W":
        return parse_walk(line.rstrip("\n").split("\t", 7)[6])
    return parse_p_path(line.split("\t", 3)[2])


def canon(a, ar, b, br):
    """An adjacency and its reverse traversal are the same edge."""
    f = ((a << 1 | ar) << _SHIFT) | (b << 1 | br)
    r = ((b << 1 | (not br)) << _SHIFT) | (a << 1 | (not ar))
    return f if f < r else r


def opener(path, mode="rt", gz=None):
    """Open `path`, gzip-compressed when its name ends in .gz.

    Pass `gz` for a file written under a temporary name, which does not carry
    the suffix of the name it will end up with. A gzip header holds the name
    the file was written under, so a layer written that way reports its .part
    name to `gzip -l`. The bases it holds are the same either way.
    """
    if gz is None:
        gz = path.endswith(".gz")
    return gzip.open(path, mode, compresslevel=1) if gz else open(path, mode)


def remove_unfinished(*paths):
    """Remove each .part file that was never renamed into place."""
    for path in paths:
        if path and os.path.exists(path):
            os.remove(path)


class chain:
    """Read several files as one line stream, so a pass can take the split
    pieces (S lines here, walks there) without caring that they are separate."""

    def __init__(self, paths):
        self.paths = list(paths)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def __iter__(self):
        for p in self.paths:
            with opener(p) as fh:
                yield from fh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gfa", nargs="?",
                    help="GFA with W lines, read twice; or use --pass1/--pass2")
    ap.add_argument("--pass1", action="append", default=[],
                    help="file(s) holding S lines and the reference walk(s)")
    ap.add_argument("--pass2", action="append", default=[],
                    help="file(s) holding the non-reference walks")
    ap.add_argument("--ref-sample", default="GRCh38")
    ap.add_argument("-k", "--window", type=int, default=23,
                    help="window length the layers have to hold: the guide "
                         "length plus the PAM length [23]")
    ap.add_argument("--slop", type=int, default=22)
    ap.add_argument("--dedupe-rc", action="store_true",
                    help="drop a context that is the reverse complement of "
                         "one already emitted; every measurement in this "
                         "repository was made without it")
    ap.add_argument("--edges-out", required=True)
    ap.add_argument("--runs-out", default=None)
    ap.add_argument("--min-run", type=int, default=23,
                    help="skip runs shorter than one window [23]")
    ap.add_argument("--n-samples", type=int, default=0,
                    help="use only the first N non-reference samples in sorted "
                         "order (deterministic); 0 = all")
    ap.add_argument("--count-only", action="store_true")
    ap.add_argument("--expect-edges", type=int, default=0,
                    help="graph edge count to check ref_adj + novel_adj "
                         "against, when L lines are not in the input")
    ap.add_argument("--label", default="",
                    help="tag for the SIZING line (e.g. the chromosome)")
    args = ap.parse_args()
    tag = f"[{args.label or 'layers'}]"
    # The two layers divide the windows between them at K, so neither
    # parameter is free. A window crossing a junction has at most K-1 bases on
    # each side of it, and a run shorter than K holds no window of its own.
    # Both failures are silent: the layers come out smaller and a scan over
    # them reports fewer off-targets, with nothing to say the layer was short.
    if args.slop < args.window - 1:
        sys.exit(f"--slop {args.slop} is less than K-1 = {args.window - 1}, "
                 f"so a {args.window} bp window crossing a junction with "
                 f"{args.window - 1} bases on one side of it is in no "
                 f"context. Raise --slop or lower -k.")
    if args.min_run > args.window:
        sys.exit(f"--min-run {args.min_run} is more than K = {args.window}, "
                 f"so a run of {args.window} to {args.min_run - 1} bases is "
                 f"dropped although it holds whole windows. Lower --min-run "
                 f"or raise -k.")
    pass1 = args.pass1 or ([args.gfa] if args.gfa else [])
    pass2 = args.pass2 or ([args.gfa] if args.gfa else [])
    if not pass1 or not pass2:
        sys.exit("need a gfa, or both --pass1 and --pass2")

    keep = None
    if args.n_samples:
        allsamp = set()
        with chain(pass2) as fh:
            for line in fh:
                if line[0] in "WP":
                    s = sample_of(line)
                    if s != args.ref_sample:
                        allsamp.add(s)
        keep = set(sorted(allsamp)[:args.n_samples])
        sys.stderr.write(f"{tag} restricting to {len(keep)} of "
                         f"{len(allsamp)} non-reference samples\n")

    # Pass 1: node sequences, plus the reference's adjacencies and node set.
    # Two streaming passes rather than holding every walk: the walks are two
    # orders of magnitude bigger than the sequence.
    seqs = {}
    ref_adj = set()
    ref_pos = {}            # node id -> (contig index << _POS_BITS) | offset
    ref_contigs = []
    ref_starts = []         # the contig offset each reference walk starts at
    ref_missing = set()     # reference nodes with no S line: a routing error
    n_walks = n_ref_walks = n_ref_steps = n_links = 0
    max_id = 0
    with chain(pass1) as fh:
        for line in fh:
            k = line[0]
            if k == "S":
                f = line.rstrip("\n").split("\t")
                nid = int(f[1])
                seqs[nid] = f[2]
                if nid > max_id:
                    max_id = nid
            elif k == "L":
                n_links += 1
            elif k == "W" or k == "P":
                n_walks += 1
                if sample_of(line) != args.ref_sample:
                    continue
                n_ref_walks += 1
                steps = steps_of(line)
                n_ref_steps += len(steps)
                # bp offsets along the reference walk, so that a hit in a run
                # or a context can be reported against GRCh38 rather than
                # against a node id. S lines precede the walks in every input,
                # so the lengths these offsets need are already loaded.
                base = len(ref_contigs) << _POS_BITS
                locus, off = locus_of(line)
                ref_contigs.append(locus)
                ref_starts.append(off)
                for nid, _ in steps:
                    if nid not in ref_pos:
                        ref_pos[nid] = base | off
                    sq = seqs.get(nid)
                    if sq is None:
                        ref_missing.add(nid)
                        continue
                    off += len(sq)
                for i in range(len(steps) - 1):
                    (a, ar), (b, br) = steps[i], steps[i + 1]
                    ref_adj.add(canon(a, ar, b, br))
    if max_id > _MAX_ID:
        sys.exit(f"node id {max_id} exceeds the {_MAX_ID} the adjacency "
                 f"packing allows; raise _SHIFT")
    sys.stderr.write(f"{tag} {len(seqs):,} nodes, {n_links:,} links, "
                     f"{n_walks:,} walks\n")
    if n_ref_walks == 0:
        sys.exit(f"no walks for reference sample {args.ref_sample!r}")
    if ref_missing:
        # Silently treating these as zero-length would shift every anchor
        # after them, so refuse rather than emit wrong coordinates.
        sys.exit(f"{tag} FATAL: {len(ref_missing):,} nodes on a reference walk "
                 f"have no S line (e.g. {sorted(ref_missing)[:5]}); the walk "
                 f"was routed to the wrong chromosome")
    sys.stderr.write(f"{tag} reference ({args.ref_sample}, {n_ref_walks} walk(s), "
                     f"{n_ref_steps:,} steps): {len(ref_adj):,} adjacencies, "
                     f"{len(ref_pos):,} nodes over {len(ref_contigs)} "
                     f"contig(s), walks starting at "
                     f"{min(ref_starts):,}-{max(ref_starts):,}\n")
    # Each reference node holds one anchor, the first walk to reach it winning.
    # A reference that visits a node twice therefore has two junctions with one
    # anchor between them, and the completeness argument in the module comment
    # has nothing to say about a window that crosses both: both adjacencies are
    # reference adjacencies, so no context is emitted, and both nodes are
    # reference nodes, so no run is either. Saying so here is what makes the
    # argument checkable on the graph in hand.
    revisits = n_ref_steps - len(ref_pos)
    if revisits:
        sys.stderr.write(
            f"{tag} WARNING: the reference walks take {n_ref_steps:,} steps "
            f"over {len(ref_pos):,} nodes, so {revisits:,} step(s) revisit a "
            f"node. A window that crosses two reference adjacencies the "
            f"reference never takes in a row is in no layer. Every "
            f"measurement in this repository is on a graph where this "
            f"count is zero.\n")

    def where(p):
        """The nearest reference anchor as contig:offset, or '.' when the path
        has not touched the reference yet.

        The offset is the first base of that reference node, measured along
        its contig, not the junction the record sits at. A reader placing the
        record exactly has to go to the gref coordinates gref_report.py
        writes; this is a signpost.
        """
        if p < 0:
            return "."
        return f"{ref_contigs[p >> _POS_BITS]}:{p & _POS_MASK}"

    missing = set()

    def node_seq(nid, is_rev):
        try:
            s = seqs[nid]
        except KeyError:
            missing.add(nid)
            return ""
        return revcomp(s) if is_rev else s

    def left_flank(steps, i, want):
        """Up to `want` bp ending at the right end of step i, walking left."""
        out = []
        got = 0
        while i >= 0 and got < want:
            s = node_seq(*steps[i])
            out.append(s)
            got += len(s)
            i -= 1
        return "".join(reversed(out))[-want:] if out else ""

    def right_flank(steps, i, want):
        """Up to `want` bp starting at the left end of step i, walking right."""
        out = []
        got = 0
        n = len(steps)
        while i < n and got < want:
            s = node_seq(*steps[i])
            out.append(s)
            got += len(s)
            i += 1
        return "".join(out)[:want] if out else ""

    # Pass 2: emit as we go. Contexts dedupe on the context string itself,
    # since identical sequence yields identical windows and that is all the
    # scan cares about; a per-adjacency map of contexts does not scale.
    novel_keys = set()
    seen = set()
    emitted = set()
    occurrences = n_ctx = ctx_bp = 0
    ctx_rc = ctx_rc_bp = 0
    n_run = run_bp = run_occ = run_short = 0
    hap_steps = 0
    devnull = os.devnull if args.count_only else None
    # Each layer is written under a .part name and renamed only once every
    # check at the end of this run has passed. A layer that is short of
    # windows is worse than no layer: a scan over it reports fewer
    # off-targets and nothing says the layer was at fault.
    edges_part = None if devnull else args.edges_out + ".part"
    runs_part = (None if devnull or not args.runs_out
                 else args.runs_out + ".part")
    atexit.register(remove_unfinished, edges_part, runs_part)
    edges_gz = bool(edges_part) and args.edges_out.endswith(".gz")
    runs_gz = bool(runs_part) and args.runs_out.endswith(".gz")
    with chain(pass2) as fh, \
            opener(devnull or edges_part, "wt", edges_gz) as eout:
        # Sizing has to walk the runs even when nobody wants the sequence,
        # because the run counters are only filled by the loop that writes
        # them. Gating that loop on --runs-out alone made --count-only report
        # a run layer of exactly zero on a graph that has one.
        rout = None
        if args.runs_out or devnull:
            rout = opener(devnull or runs_part, "wt", runs_gz)
        for line in fh:
            if line[0] not in "WP":
                continue
            samp = sample_of(line)
            if samp == args.ref_sample:
                continue
            if keep is not None and samp not in keep:
                continue
            steps = steps_of(line)
            ns = len(steps)
            hap_steps += ns

            # One dict lookup per step, shared by both layers: whether this is
            # a reference node, and the last reference position at or before
            # it. The run layer then needs no lookups of its own.
            isref = [False] * ns
            anchor = [-1] * ns
            cur = -1
            for i in range(ns):
                pos = ref_pos.get(steps[i][0], -1)
                if pos >= 0:
                    isref[i] = True
                    cur = pos
                anchor[i] = cur

            for i in range(ns - 1):
                (a, ar), (b, br) = steps[i], steps[i + 1]
                key = canon(a, ar, b, br)
                if key in ref_adj:
                    continue
                occurrences += 1
                novel_keys.add(key)
                ctx = left_flank(steps, i, args.slop) + \
                    right_flank(steps, i + 1, args.slop)
                if ctx in seen:
                    continue
                seen.add(ctx)
                # A context and its reverse complement spell the same windows,
                # and a scan reads both strands, so one of the pair covers
                # every window the other does. The pair arises whenever two
                # haplotypes traverse one junction in opposite directions.
                # Counting the second of each pair says what dropping them
                # would save; dropping them changes the size of the layer, so
                # it is asked for rather than assumed.
                rc = revcomp(ctx)
                if rc != ctx and rc in seen:
                    ctx_rc += 1
                    ctx_rc_bp += len(ctx)
                    if args.dedupe_rc:
                        continue
                ctx_bp += len(ctx)
                eout.write(f">edge|{'<' if ar else '>'}{a}|"
                           f"{'<' if br else '>'}{b}|{where(anchor[i])}|"
                           f"{n_ctx}\n")
                for j in range(0, len(ctx), 60):
                    eout.write(ctx[j:j + 60] + "\n")
                n_ctx += 1

            if rout is None:
                continue
            # Maximal stretches of consecutive non-reference nodes that no
            # earlier walk has already emitted, so every node's sequence is
            # written exactly once. This is what node-disjointness buys the
            # gref cover: deduping whole runs instead leaves the same node in
            # every distinct run that contains it, which on chrY cost 10x.
            #
            # Splitting a run at an already-emitted node is safe: the split
            # point is an adjacency between two non-reference nodes, which can
            # never be a reference adjacency, so the edge layer above has
            # already covered every window crossing it.
            i = 0
            while i < ns:
                if isref[i] or steps[i][0] in emitted:
                    i += 1
                    continue
                j = i
                while j < ns and not isref[j] and steps[j][0] not in emitted:
                    j += 1
                run = steps[i:j]
                at = anchor[i]
                i = j
                run_occ += 1
                for n2, _ in run:
                    emitted.add(n2)
                seq = "".join(node_seq(n2, r) for n2, r in run)
                if len(seq) < args.min_run:
                    run_short += 1
                    continue
                rout.write(f">run|{run[0][0]}|{run[-1][0]}|{len(run)}|"
                           f"{where(at)}|{n_run}\n")
                for j in range(0, len(seq), 60):
                    rout.write(seq[j:j + 60] + "\n")
                n_run += 1
                run_bp += len(seq)
        if rout is not None:
            rout.close()

    sys.stderr.write(
        f"{tag} {hap_steps:,} non-reference steps; "
        f"edges: {occurrences:,} novel traversals over {len(novel_keys):,} "
        f"adjacencies, {n_ctx:,} distinct contexts ({ctx_bp:,} bp, "
        f"{ctx_rc:,} of them reverse complements of another "
        f"({ctx_rc_bp:,} bp){', dropped' if args.dedupe_rc else ''}); "
        f"runs: {run_occ:,} node-disjoint stretches over {len(emitted):,} "
        f"non-reference nodes, {n_run:,} emitted ({run_bp:,} bp), "
        f"{run_short:,} below {args.min_run} bp\n")
    sys.stderr.write(
        f"SIZING\tlabel={args.label}\tsamples={len(keep) if keep else 'all'}\t"
        f"nodes={len(seqs)}\tlinks={n_links}\tref_adj={len(ref_adj)}\t"
        f"ref_nodes={len(ref_pos)}\thap_steps={hap_steps}\t"
        f"novel_traversals={occurrences}\tnovel_adj={len(novel_keys)}\t"
        f"contexts={n_ctx}\tctx_bp={ctx_bp}\t"
        f"ctx_rc={ctx_rc}\tctx_rc_bp={ctx_rc_bp}\t"
        f"dedupe_rc={int(bool(args.dedupe_rc))}\t"
        f"run_nodes={len(emitted)}\trun_stretches={run_occ}\truns={n_run}\t"
        f"run_bp={run_bp}\n")

    # ref_adj + novel_adj counts the adjacencies actually traversed by a path,
    # so it can only be <= the graph's edge count. The two readings of a
    # shortfall are very different:
    #
    #   * edges no path uses. Benign here -- an untraversed edge carries no
    #     path window, so emitting no context for it loses nothing and avoids
    #     a false positive. Minigraph-Cactus "full" graphs retain some of
    #     these (measured: 1,011 of 1,836,178 on chr20, 0.055%, alongside 3
    #     nodes on no path), where the clipped graph had none.
    #   * a split that routed a node away from a walk that needs it. That
    #     WOULD lose windows, and is what this check was written to catch.
    #
    # The two are distinguished by the node partition: nodes - (ref + run) is
    # the count of nodes on no path at all, reported below. A shortfall with
    # a sound node partition and no `missing` ids is the first case.
    #
    # tot > expect is impossible without a bug, so that stays an error.
    expect = n_links or args.expect_edges
    if expect:
        tot = len(ref_adj) + len(novel_keys)
        if tot == expect:
            verdict = "MATCH"
        elif tot < expect:
            verdict = (f"{expect - tot:,} edges on no path "
                       f"({100 * (expect - tot) / expect:.3f}%)")
        else:
            verdict = f"ERROR: {tot - expect:,} MORE than the graph has"
        sys.stderr.write(f"{tag} edge accounting: {len(ref_adj):,} ref + "
                         f"{len(novel_keys):,} novel = {tot:,} vs {expect:,} "
                         f"graph edges ({verdict})\n")
        # More traversed adjacencies than the graph has edges cannot happen
        # unless the adjacency packing has collided two different edges onto
        # one key, or the input's L lines belong to another graph. Either way
        # the layers are built on a graph this run did not read, so they are
        # not written.
        if tot > expect:
            sys.exit(2)
    # The node partition tells the two readings apart, but only once the run
    # loop has filled `emitted`. That loop is skipped when no run output was
    # asked for and sizing was not requested either, and claiming a partition
    # from an empty set would be nonsense.
    if rout is not None:
        on_path = len(ref_pos) + len(emitted)
        sys.stderr.write(f"{tag} node accounting: {len(ref_pos):,} reference + "
                         f"{len(emitted):,} non-reference = {on_path:,} vs "
                         f"{len(seqs):,} graph nodes "
                         + ("(MATCH)\n" if on_path == len(seqs)
                            else f"({len(seqs) - on_path:,} nodes on no "
                                 f"path)\n"))
    if missing:
        sys.stderr.write(f"{tag} FATAL: {len(missing):,} node ids referenced by "
                         f"a walk had no S line (e.g. {sorted(missing)[:5]})\n")
        sys.exit(2)

    # Every check passed, so the layers are what they claim to be.
    for part, final in ((edges_part, args.edges_out),
                        (runs_part, args.runs_out)):
        if part:
            os.replace(part, final)


if __name__ == "__main__":
    main()
