# panoff

Find CRISPR off-target sites across a whole pangenome, using the off-target
tool you already have.

Searching a graph directly is hard, so panoff doesn't. It turns the graph into
a small set of ordinary FASTA files, the *cover*, that spell every window any
haplotype spells. You scan the cover with a normal linear engine, and panoff
maps the hits back to reference and assembly coordinates.

The cover has two halves, and vg builds both:

- the **gref**, vg's graph-reference path cover (`vg paths --compute-gref`)
- the **junction tigs**, short sequences for everything the gref misses
  (`vg unitigs -r`)

On HPRC v2.1 (464 haplotypes) the cover is 6.03 Gbp standing in for 1.3 Tbp of
haplotype sequence, 216x less. A scan of it reports exactly the same
off-targets as a scan of every haplotype, at 0 to 4 mismatches, in 88 s of
engine time per guide panel. That is 2.3x the cost of scanning GRCh38 alone.

panoff is research code. There is no release and no `pip install`: you clone
it and run the scripts with `python3 -I`. The hit table format is stable;
script options may still change.

## What you need

- **A pangenome graph as a GBZ that carries a gref** (paths named `gref_*`).
  `cactus-graphmap-join --gref` writes one. If yours has none, see
  [No gref in your graph?](#no-gref-in-your-graph)
- **The gref segs table** for that graph. HPRC releases ship it beside the
  graph. Only the coordinate report needs it.
- **A guide panel**: one guide per line, `id <TAB> 20 bp spacer`, no PAM.
  `make_guides.py` can draw one from a FASTA.
- **Python 3, numpy, and vg 1.79.0 or later** on your PATH.

Two extras are optional:

- A built vg source checkout lets you compile `tools/cover_check`, which
  proves a cover is exact. A release binary is not enough for this one.
- Cas-OFFinder 2.4.1 with an OpenCL runtime gives you a second engine. The
  scanner in `src/panoff/scan.py` works on its own.

To see where you stand:

```bash
scripts/check_env.sh     # lists each dependency and what it is for
make check               # self-tests, a few seconds
make smoke               # the whole route on a 172 kbp test graph, a few seconds
```

Add `VG=/path/to/vg` to either `make` target to use a specific vg binary or
built checkout.

### Docker

The image has everything, including Cas-OFFinder on a CPU OpenCL device:

```bash
docker build -t panoff .                        # ~30 min, almost all of it vg
docker run --rm panoff make check VG=/opt/vg
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" -w /data panoff \
    make_cover.sh --gbz yours.gbz
```

Pass `--user` whenever you write to a mounted directory, or the writes fail.
On a cluster, convert the image once and keep the SIF on shared storage:

```bash
docker save panoff:latest -o panoff.tar
singularity build panoff.sif docker-archive://panoff.tar
```

## Quickstart

```bash
# 1. Build the cover. Writes mine.gref.fa, mine.tigs.fa and mine.tigs.gaf
scripts/make_cover.sh --gbz yours.gbz --out-prefix mine

# 2. Get a guide panel (or bring your own)
python3 -I src/panoff/make_guides.py mine.gref.fa -k 20 --seed 1 -o guides.txt

# 3. Scan both halves of the cover with the same panel
python3 -I src/panoff/scan.py mine.gref.fa --guides guides.txt \
    --pam NGG --max-mm 4 -o hits.gref.tsv
python3 -I src/panoff/scan.py mine.tigs.fa --guides guides.txt \
    --pam NGG --max-mm 4 -o hits.tigs.tsv

# 4. List the windows to place. Here, the tig hits, which the gref alone
#    cannot place
printf '#guide\twindow\n' > windows.tsv
awk -F'\t' '!/^#/{print $1"\t"$5}' hits.tigs.tsv | sort -u >> windows.tsv

# 5. Put them in reference and assembly coordinates
python3 -I src/panoff/gref_report.py --report windows.tsv \
    --gref-hits hits.gref.tsv --segs yours.gref-segs.tsv.gz \
    --tigs-gaf mine.tigs.gaf --tigs-hits hits.tigs.tsv -o placed.tsv

# 6. Check those coordinates against the graph's own haplotypes
vg paths -x yours.gbz -F -H > haps.fa
python3 -I src/panoff/verify_gref_coords.py placed.tsv haps.fa
```

If you built `tools/cover_check`, you can also prove the cover holds exactly
the haplotypes' windows:

```bash
make -C tools/cover_check VG=/path/to/vg/checkout
tools/cover_check/cover_check -k 23 yours.gbz mine.gref.fa mine.tigs.fa
```

It exits 0 when the cover is exact. Pass the plain GBZ (the one without gref
paths) if you have it. Against a gref-bearing GBZ the check still covers the
tigs fully, but it cannot catch a gref fragment that no haplotype spells.

**Keep K consistent.** K is the guide length plus the PAM length, 23 for a
20 bp spacer and NGG. A cover built at one K silently loses hits for a longer
guide or PAM, so rebuild it if either changes. `make_cover.sh` works K out
from `--guide-len` and `--pam` for you.

For the HPRC v2.1 graph, expect the cover build to take about 11 min and
35 GB, and `cover_check` about 22 min and 70 GB. Put the cover on node-local
disk before scanning: on shared storage the scan runs at 26 Mbp/s instead of
57 to 81.

## No gref in your graph?

`vg paths --compute-gref` adds the gref paths and writes the segs table. It
cannot write into a GBZ, so convert on the way in and out:

```bash
vg convert -p plain.gbz > plain.pg
vg paths -x plain.pg --compute-gref -Q GRCh38 \
    --gref-segs yours.gref-segs.tsv > gref.pg
vg convert -f gref.pg > gref.gfa
vg gbwt -G gref.gfa -g yours.gbz --gbz-format
```

`-Q` picks the reference paths by name prefix. Keep `plain.gbz` around for
`cover_check`.

## What comes out

**The cover**, from `make_cover.sh`:

| file | what it holds |
|---|---|
| `PREFIX.gref.fa` | the graph's `gref_` paths |
| `PREFIX.tigs.fa` | the junction tigs |
| `PREFIX.tigs.gaf` | where each tig lies on the gref, with a CIGAR |

**The hit table**, the same for every engine:

```
#guide	contig	start	strand	window	mismatches
g019	gref_GRCh38#0#chrEBV_4_alt	836	+	CAGCCGACCGGCCCCACTCCGGG	0
```

`start` is 0-based on the forward strand of the FASTA record, and `window` is
the matched sequence as read on `strand`. An optional `bulges` column follows.

**The placement table**, from `gref_report.py`. It has one row per guide,
window and placement, with these columns added:

| column | what it holds |
|---|---|
| `layer` | where the window was found, such as `tig` |
| `placements` | how many distinct places on the gref this window has |
| `gref_match` | `exact`, `substitution`, `insertion`, `deletion` or `both` |
| `gref_contig`, `gref_offset` | the gref path and 0-based offset |
| `source_path`, `source_start`, `source_end`, `source_strand` | the assembly contig the gref fragment came from |
| `ref_contig`, `ref_start`, `ref_end` | the reference interval that fragment hangs off |
| `snarl` | the top-level snarl |

Only `exact` means the gref spells the window at that spot. The other labels
say where the window sits, not what the gref spells there. A window with no
placement has `placements` of 0 and dots in the coordinate columns.

## Using your own off-target engine

You can plug in any engine with a command template and a column map. Test it
first, then run it:

```bash
# Does the engine give the right answer on the tricky cases?
python3 -I src/panoff/engine_conformance.py --engine external \
    --command 'src/panoff/mock_engine.sh {fasta} {guides} {out} {pam} {max_mm}' \
    --map 'contig=1,start=2,guide=3,mismatches=4,strand=5' \
    --start-base 1 --skip 1

# Run it over the cover
python3 -I src/panoff/engine.py --engine external --layer mine.tigs.fa \
    --guides guides.txt --command '...' --map '...' -o hits.tsv
```

- `--command` placeholders are `{fasta}`, `{guides}`, `{out}`, `{pam}`,
  `{max_mm}` and `{bulges}`.
- `--map` takes 1-based column numbers for `guide`, `contig`, `start`,
  `strand` and `mismatches`, and optionally `window` and `bulges`.
- `--start-base 1` is for a 1-based engine, `--skip N` drops header lines, and
  `--delim` sets a separator other than tab.
- `--keep-raw DIR` saves the engine's untouched output, which helps when a
  mapping comes out wrong.

The conformance test plants the cases engines tend to disagree on (both
strands, hits at record ends, PAM wildcards, N bases) and requires an exact
match with a brute-force answer. panoff's rule for N is that it costs one
mismatch in the protospacer and never matches in the PAM.

**Cas-OFFinder** is built in as `--engine cas-offinder`. On a machine without
a GPU driver, build it against [pocl](http://portablecl.org/) and pass
`--device C`. It passes the conformance test and agrees with `scan.py` row for
row on a 30-way chr20 graph (1,361,665 hits).

**Bulges.** A cover holds K-1 bases either side of a junction, which is right
for a mismatch-only search. An engine looking for bulges of B bases needs B
more. Tell `engine.py` with `--bulges B` and it stops if the cover is too
narrow, unless you pass `--allow-short-slop`.

## Limits

- **Mismatches only.** `scan.py` counts substitutions, not bulges.
- **One K per cover.** Rebuild the cover for a longer guide or PAM.
- **Some windows have no single coordinate.** A window that spans a junction
  between two places is reported with its layer and no coordinate. So is a
  hit in a tig that lies on no gref path (0.194% of tigs on HPRC v2.1).
- **Tig names last for one run.** `vg unitigs` renumbers tigs every time, so
  the hits and the GAF given to `gref_report.py` must come from the same run.
- **panoff searches what the graph holds.** A clipped graph has already lost
  sequence that does not align to its reference, centromeres included.
- **A mismatch search is not a safety assessment.** panoff does not design or
  score guides, and it is no substitute for experimental confirmation.

## Troubleshooting

| what you see | what to do |
|---|---|
| `no path in ... has the prefix 'gref_'` | The graph has no gref. See [No gref in your graph?](#no-gref-in-your-graph), or pass `--gref-prefix` if yours are named differently |
| `--compute-gref writes paths into the graph, but ... is in a read-only format` | Convert the GBZ with `vg convert -p` first |
| `this vg has no 'unitigs' subcommand` | Upgrade vg to 1.79.0 or later |
| `skipping cover_check: VG names no built vg source checkout` | Not an error. Point `VG=` at a built checkout if you want the proof |
| `FATAL: every row of ... is too short to read` | The segs table predates vg 1.77.0. Rebuild the gref with a newer vg |
| `FATAL: ... gref fragments in ... are absent from ...` | The hits and the segs table come from different graphs |
| `FATAL: tig uN is in ... but not in ...` | The hits and the GAF come from different `vg unitigs` runs |
| `FATAL: the placement in ... carries no CIGAR` | Pass the run's GAF as `--tigs-gaf` instead of the FASTA as `--tigs` |
| `FATAL: <engine> exited 0 and wrote no output` | The engine could not read the FASTA. Cas-OFFinder reads only plain FASTA and 2bit |
| `cover_check` reports MISSING | You are checking at a larger K than the cover was built with |
| Cas-OFFinder finds no device | Build it against pocl and pass `--device C` |
| a tool in the container cannot write | Add `--user "$(id -u):$(id -g)"` |
| `scan.py` is slow on the tigs | Pass `--pack 32000000` to join the short records into buffers |
| the whole scan is slow | Move the cover to node-local disk |

## How well it works

All of this is on `hprc-v2.1-mc-grch38`, a clipped graph of 464 haplotypes,
searching NGG with up to 4 mismatches. The panel is the BCL11A +58 enhancer
guide of exagamglogene autotemcel plus three decoys
(`reproduce/panel.bcl11a.txt`). It is a worked example, not an assessment of
the therapy.

- **Exact.** `cover_check` finds no missing and no extra windows among 3.05
  billion. Cas-OFFinder reports the same 1,692 targets on the cover as on all
  the haplotype paths.
- **Small.** The cover is 6.03 Gbp against 1.3 Tbp of haplotype paths, 216x
  less.
- **Fast.** A panel takes 88 s of engine time against 38.6 s for GRCh38
  alone. Scanning every haplotype instead took 13 to 20 core-hours. The core
  count of the cover run was not recorded, so that comparison is rough.
- **It finds what the reference cannot.** rs114518452 (chr2:210,530,659 G>C)
  creates a PAM and with it a 3-mismatch site for this guide. A GRCh38 scan
  reports nothing there. The cover reports the site and its coordinate, and
  the site is carried by the same six haplotypes the release VCF calls.
- **Coordinates hold up.** On two earlier graphs, 6,738 of 6,745 reported
  assembly coordinates were verified against the haplotype paths and none was
  wrong. The other 7 could not be checked.
- **It scales.** The gref does not grow with more haplotypes, and the tigs
  grow roughly as the square root of the haplotype count (measured on chr20
  and chr6). The advantage over scanning every haplotype widens as graphs
  grow.

One caveat is about the graph and not about panoff. Scanning the original
assemblies finds 1,708 targets, 16 more than the graph holds. All 16 are in
sequence that graph construction clipped out, such as the acrocentric short
arms. Guides that target pericentromeric or acrocentric sequence are not
screened by a clipped graph.

### The older three-layer stack

`layers.py` builds an earlier reduction: the reference, runs of non-reference
nodes, and 44 bp of context around each junction. On the clipped HPRC v1.1
graph (88 haplotypes) it is 7.778 Gbp, 31.9x less than the haplotypes and
2.51x the size of GRCh38, with 100% recall on chrY, chr22 and chr20. These
figures are for a different graph and a different design, so don't set them
beside the cover's.

## Layout

```
scripts/             make_cover.sh, check_env.sh, scaling_curve.sh
src/panoff/
  scan.py              the scanner: FASTA + guides -> hit table
  make_guides.py       draw a guide panel from a FASTA
  engine.py            run any engine behind the same hit table
  engine_conformance.py  test an engine before trusting it
  gref_report.py       put windows in reference coordinates
  verify_gref_coords.py  check those coordinates against the haplotypes
  locus.py, novelty.py   collate hits into loci the reference lacks
  compare.py           recall and precision against a truth table
  layers.py            the older three-layer stack
tools/cover_check/   C++ checker that a cover is exact
tests/data/          small real graphs for the self-tests
reproduce/           drivers for the whole-genome and cluster measurements
```

Defaults are `--pam NGG`, `--max-mm 4` and `--guide-len 20`.

The `reproduce/` drivers find the code through `$PANOFF`. Run them from the
directory holding the data, not from the checkout. The graphs they measure are
too large to ship, so start with `make smoke` for anything quick.

## License

MIT. See `LICENSE`.
