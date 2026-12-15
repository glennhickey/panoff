#!/usr/bin/env python3
"""Brute-force reference for cover_check, for small inputs.

Spell every path of a GFA file (P and W lines) and every record of some FASTA
files, cut both into K-windows, and print the report of cover_check without
its graph_windows_read row. That row counts windows as the GBWT search
enumerates them, which this script does not imitate. Every other row, the
examples and the verdict line come out in the same form and order as
cover_check prints them, so the two outputs can be compared with diff.

Usage:
  brute_force.py spell GRAPH.gfa                  print the paths as FASTA
  brute_force.py compare K GRAPH.gfa COVER.fa...  print the report

This shares no code with cover_check: a window is kept as a string, not as a
number.
"""
import gzip
import re
import sys

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
# cover_check orders bases A < C < N < G < T and puts windows with N last.
RANK = str.maketrans("ACNGT", "01234")

# The whitespace that bytes.strip() cuts off a line, which is what scan.py
# and cover_check both cut off a line of FASTA.
SPACE = " \t\n\v\f\r"


def normalize(sequence):
    """Return the sequence in upper case with every byte outside ACGT as N."""
    return "".join(c if c in "ACGT" else "N" for c in sequence.upper())


def reverse_complement(sequence):
    return "".join(COMPLEMENT[c] for c in reversed(sequence))


def sort_key(window):
    return ("N" in window, window.translate(RANK))


def window_key(window):
    """Return the orientation of a window that cover_check prints for it."""
    window = normalize(window)
    return min(window, reverse_complement(window), key=lambda w: w.translate(RANK))


def windows(sequence, k):
    return [window_key(sequence[i:i + k]) for i in range(len(sequence) - k + 1)]


def spell_paths(gfa_path):
    """Yield (name, sequence) for each P and W line of a GFA file."""
    nodes, walks = {}, []
    with open(gfa_path) as gfa:
        for line in gfa:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S":
                nodes[fields[1]] = fields[2]
            elif fields[0] == "P":
                walks.append((fields[1], [(s[:-1], s[-1] == "-") for s in fields[2].split(",")]))
            elif fields[0] == "W":
                name = "#".join(fields[1:4])
                steps = re.findall(r"([<>])([^<>]+)", fields[6])
                walks.append((name, [(node, side == "<") for side, node in steps]))
    for name, walk in walks:
        yield name, "".join(reverse_complement(normalize(nodes[n])) if reverse else nodes[n]
                            for n, reverse in walk)


def fasta_records(path):
    """Yield the sequence of each record.

    A line is cut at a newline, stripped of the whitespace at its two ends,
    and joined to the record. A line whose first byte is '>' starts a record;
    that test comes before the stripping, as it does in scan.py.
    """
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="latin-1", newline="\n") as fasta:
        sequence = None
        for line in fasta:
            header = line.startswith(">")
            line = line.strip(SPACE)
            if header:
                if sequence is not None:
                    yield sequence
                sequence = ""
            elif line:
                if sequence is None:
                    raise ValueError(path + " has sequence before its first header")
                sequence += line
        if sequence is not None:
            yield sequence


def row(label, keys_or_counts):
    without_n, with_n = keys_or_counts
    print("%-20s %12d %12d %12d" % (label, without_n + with_n, without_n, with_n))


def split(keys):
    with_n = sum("N" in key for key in keys)
    return len(keys) - with_n, with_n


# The prefix vg gives the paths of a gref cover, which cover_check also keys
# on. A graph carrying them already spells every window its own gref records
# spell, so PHANTOM on such a graph holds only over the junction tigs.
GREF_PREFIX = "gref_"


def compare(k, gfa_path, fasta_paths, examples=3):
    haplotypes = set()
    gref_in_graph = False
    for name, sequence in spell_paths(gfa_path):
        if name.startswith(GREF_PREFIX):
            gref_in_graph = True
        haplotypes.update(windows(sequence, k))
    cover, counts = set(), [0, 0]
    for path in fasta_paths:
        for sequence in fasta_records(path):
            for key in windows(sequence, k):
                cover.add(key)
                counts["N" in key] += 1
    missing = sorted(haplotypes - cover, key=sort_key)
    phantom = sorted(cover - haplotypes, key=sort_key)
    print("K %d" % k)
    print("%-20s %12s %12s %12s" % ("#windows", "total", "without_N", "with_N"))
    row("cover_windows", counts)
    row("haplotype_distinct", split(haplotypes))
    row("cover_distinct", split(cover))
    row("MISSING", split(missing))
    row("PHANTOM", split(phantom))
    for key in missing[:examples]:
        print("MISSING_example " + key)
    for key in phantom[:examples]:
        print("PHANTOM_example " + key)
    verdict = "PASS" if not missing and not phantom else "FAIL"
    scope = ("tigs-only-graph-carries-gref" if gref_in_graph
             else "whole-cover")
    print("VERDICT %s K=%d MISSING=%d PHANTOM=%d PHANTOM_SCOPE=%s"
          % (verdict, k, len(missing), len(phantom), scope))
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    if sys.argv[1] == "spell":
        for name, sequence in spell_paths(sys.argv[2]):
            print(">" + name)
            print(sequence)
    else:
        sys.exit(compare(int(sys.argv[2]), sys.argv[3], sys.argv[4:]))
