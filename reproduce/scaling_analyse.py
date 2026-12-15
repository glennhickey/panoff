"""Read the cover-growth curves and say how the cover scales with haplotypes.

Usage: scaling_analyse.py LABEL=shards.tsv [LABEL=shards.tsv ...]

Each shard file is the collated output of scaling_curve.sbatch: a seed, then
the ten columns of scaling_curve.sh's curve.tsv. Give one file per chromosome
to compare them.

The cover is fitted as a power law in the haplotype count, y = c * haps^a, by
least squares on log(y) against log(x). The fit runs over the individual draws
rather than the per-count means. Fitting means makes the exponent look far
better determined than it is: averaging three draws smooths away the scatter
that different haplotypes produce, and least squares then reports that
smoothness as precision. On this data that understates the standard error
about fivefold, enough to turn two chromosomes that agree into two that
appear to differ.

The scatter is a real property of the quantity, not measurement error: which
haplotypes are drawn changes how much junction sequence they contribute. So it
belongs in the uncertainty on the exponent, which is what decides whether two
chromosomes share a growth law.
"""
import sys
import math
import statistics as st
from collections import defaultdict

FIELDS = 11


def read_shards(path):
    """Draws from one chromosome: haplotype count against each measured size.

    A row whose cover_check did not pass is dropped. A cover that lost windows
    is not a point on a curve about that cover's size.
    """
    draws = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) != FIELDS:
            continue
        if f[10] != "PASS":
            sys.stderr.write(f"{path}: dropping a draw with check={f[10]}\n")
            continue
        draws.append(dict(seed=int(f[0]), haps=int(f[2]), gref_bp=int(f[3]),
                          gref_rec=int(f[4]), tigs_bp=int(f[5]),
                          tigs_rec=int(f[6]), unanch=int(f[7]),
                          share=float(f[9])))
    if not draws:
        sys.exit(f"{path}: no usable draws")
    return draws


def fit_power_law(xs, ys):
    """Return the exponent of y = c * x^a, log(c), the exponent's standard
    error, and the worst relative residual.

    @pre At least three points, so there is a residual to estimate error from.
    """
    n = len(xs)
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = st.mean(lx), st.mean(ly)
    sxx = sum((p - mx) ** 2 for p in lx)
    a = sum((p - mx) * (q - my) for p, q in zip(lx, ly)) / sxx
    b = my - a * mx
    sse = sum((q - (a * p + b)) ** 2 for p, q in zip(lx, ly))
    se = math.sqrt(sse / (n - 2) / sxx) if n > 2 else float("nan")
    worst = max(abs(math.exp(a * p + b) / q - 1) for p, q in zip(lx, ys))
    return a, b, se, worst


def by_count(draws, key):
    """Mean of one measured size at each haplotype count."""
    acc = defaultdict(list)
    for d in draws:
        acc[d["haps"]].append(d[key])
    return {h: st.mean(v) for h, v in acc.items()}


QUANTITIES = (("tigs bases", "tigs_bp"),
              ("tigs records", "tigs_rec"),
              ("unanchored tigs", "unanch"))


def report_curve(label, draws):
    gref_bp = draws[0]["gref_bp"]
    gref_rec = draws[0]["gref_rec"]
    print(f"### {label}: gref {gref_bp:,} bp in {gref_rec:,} records, the same"
          " in every subset")
    print("%6s %5s %14s %8s %13s %9s %8s %9s" % (
        "haps", "draws", "tigs_bp", "spread", "tigs_rec", "share", "unanch",
        "unanch%"))
    print("-" * 80)
    grouped = defaultdict(list)
    for d in draws:
        grouped[d["haps"]].append(d)
    for haps in sorted(grouped):
        g = grouped[haps]
        tb = [d["tigs_bp"] for d in g]
        rec = st.mean(d["tigs_rec"] for d in g)
        un = st.mean(d["unanch"] for d in g)
        print("%6d %5d %14s %7.3fx %13s %8.2f%% %8.0f %8.4f%%" % (
            haps, len(g), f"{int(st.mean(tb)):,}",
            max(tb) / min(tb), f"{int(rec):,}",
            100 * st.mean(d["share"] for d in g), un, 100 * un / rec))
    print()


def report_fits(curves):
    """Exponents, and the slope over the top of the range beside each one.

    One power law across the whole range hides a growth rate that is itself
    changing. Refitting the largest counts says what the law is where the
    pangenomes actually are.
    """
    print("### exponents against haplotype count, from the individual draws")
    print("%-8s %-16s %5s %-20s %-11s %s" % (
        "chrom", "quantity", "draws", "exponent", "worst resid",
        "top-half slope"))
    print("-" * 84)
    fits = defaultdict(dict)
    for label, draws in curves.items():
        haps = [d["haps"] for d in draws]
        counts = sorted(set(haps))
        top = counts[len(counts) // 2]
        for name, key in QUANTITIES:
            ys = [d[key] for d in draws]
            a, b, se, worst = fit_power_law(haps, ys)
            # Keyed, not positional: the exponent and its error read alike as
            # bare numbers, and reading log(c) out of the error's slot gives
            # c near 1, which quietly turns an extrapolation into the
            # haplotype count itself.
            fits[name][label] = {"exponent": a, "log_c": b, "stderr": se}
            hi = [(h, y) for h, y in zip(haps, ys) if h >= top]
            loc, _, _, _ = fit_power_law([h for h, _ in hi],
                                         [y for _, y in hi])
            print("%-8s %-16s %5d %6.3f +/- %-11.3f %9.1f%%   %6.3f (haps>=%d)"
                  % (label, name, len(draws), a, se, 100 * worst, loc, top))
        print()
    return fits


def report_agreement(fits, labels):
    """Whether two chromosomes' exponents are far apart next to their error.

    Two slopes differ meaningfully only when the gap outruns the uncertainty in
    the gap, which adds in quadrature.
    """
    print("### chromosome against chromosome")
    for name, _ in QUANTITIES:
        f1, f2 = fits[name][labels[0]], fits[name][labels[1]]
        a1, se1 = f1["exponent"], f1["stderr"]
        a2, se2 = f2["exponent"], f2["stderr"]
        sed = math.hypot(se1, se2)
        z = (a1 - a2) / sed if sed else float("inf")
        print("  %-16s %s %.3f vs %s %.3f   gap %+.3f +/- %.3f  (%+.1f sigma)"
              "  %s" % (name, labels[0], a1, labels[1], a2, a1 - a2, sed, z,
                        "consistent" if abs(z) < 2 else "DIFFER"))
    print()
    print("  A shared exponent makes the growth law a property of the method")
    print("  rather than of one chromosome. The tigs share is expected to")
    print("  differ: it is a ratio against that chromosome's own gref.")
    print()


def report_unanchored(curves, labels):
    """The share of the cover that gref cannot place, side by side.

    This is the comparable quantity across chromosomes, where the tigs share
    is not: it is a fraction of the tigs layer itself.
    """
    print("### unanchored tigs as a share of the tigs layer")
    print("%6s  %s" % ("haps", "  ".join("%-12s" % l for l in labels)))
    print("-" * (8 + 14 * len(labels)))
    rec = {l: by_count(curves[l], "tigs_rec") for l in labels}
    un = {l: by_count(curves[l], "unanch") for l in labels}
    for haps in sorted({h for l in labels for h in rec[l]}):
        cells = []
        for l in labels:
            if haps in rec[l]:
                cells.append("%-12s" % f"{100 * un[l][haps] / rec[l][haps]:.4f}%")
            else:
                cells.append("%-12s" % "-")
        print("%6d  %s" % (haps, "  ".join(cells)))
    print()


def report_extrapolation(curves, fits):
    """What the cover would cost at haplotype counts beyond the curve.

    Brute force scans every haplotype, so it grows with the haplotype count
    while the cover grows with a power of it well under one. These rows are
    extrapolation, not measurement, and the exponent is only pinned down over
    the range that was measured.
    """
    print("### extrapolating each cover, its own gref held constant")
    for label, draws in curves.items():
        gref = draws[0]["gref_bp"]
        fit = fits["tigs bases"][label]
        a = fit["exponent"]
        c = math.exp(fit["log_c"])
        print(f"  {label}: gref {gref / 1e6:.1f} Mbp, tigs ~ haps^{a:.3f}")
        for h in (465, 1000, 2000, 10000):
            tigs = c * h ** a
            cover = gref + tigs
            print(f"    {h:6d} haps: cover {cover / 1e6:8.1f} Mbp"
                  f"  share {100 * tigs / cover:5.1f}%"
                  f"  brute force {h * gref / 1e6:10.0f} Mbp"
                  f"  ({h * gref / cover:8.1f}x)")
    print()


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__.strip().splitlines()[2])
    curves = {}
    for arg in sys.argv[1:]:
        label, sep, path = arg.partition("=")
        if not sep:
            label, path = path or label, label
        curves[label] = read_shards(path)

    for label, draws in curves.items():
        report_curve(label, draws)
    fits = report_fits(curves)
    labels = list(curves)
    if len(labels) > 1:
        report_agreement(fits, labels)
    report_unanchored(curves, labels)
    report_extrapolation(curves, fits)


if __name__ == "__main__":
    main()
