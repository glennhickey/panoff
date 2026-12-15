# panoff

CRISPR off-target search against a pangenome graph, by linear reduction.

Searching a graph directly is hard. Instead `panoff` reduces the graph to a
small set of FASTA layers that provably contain every window any haplotype
spells, and then lets an ordinary linear scanner do the search.

Most of that reduction is vg's work. `vg paths --compute-gref` builds the
graph-reference path cover and `vg unitigs -r` builds the junction tigs that
cover what the gref misses. panoff drives those two commands, scans the result
with the engine of your choice, and maps each hit back to a reference
coordinate. The graph work is vg's; the harness around it is panoff's.

So panoff does three jobs: get the sequence out of the graph, hand it to
off-target software that has never heard of graphs, and consolidate the hits
back onto the graph and onto the assemblies the graph was built from. That is
three shell scripts in `scripts/` and eleven Python scripts in `src/panoff/`.
Nothing here is compiled except `tools/cover_check`, which is optional.

Throughout, the *cover* is the gref together with its junction tigs, and the
*gref* on its own is vg's graph-reference path cover, which the cover takes as
an input. The *stack* is an earlier three-layer reduction, which `layers.py`
builds: "The three-layer stack" is about that one, and everything before it is
about the cover.

On `hprc-v2.1-mc-grch38`, 464 haplotypes, the cover is 6.03 Gbp of FASTA
standing in for 1.3 Tbp of haplotype sequence — 216x less — and a scan of it
reports the same off-target set as a scan of every haplotype, at every
mismatch count from 0 to 4. One guide panel costs 88 s of engine time, 2.3x a
scan of GRCh38 alone.

## Contents

- [Does this apply to you?](#does-this-apply-to-you)
- [Installing](#installing)
  - [Dependencies](#dependencies)
  - [Which vg](#which-vg)
  - [The Docker image](#the-docker-image)
- [Status](#status)
- [Quickstart](#quickstart)
  - [What a run looks like](#what-a-run-looks-like)
- [Bringing your own graph](#bringing-your-own-graph)
  - [Making a gref, if the graph arrived without one](#making-a-gref-if-the-graph-arrived-without-one)
- [What comes out](#what-comes-out)
- [Troubleshooting](#troubleshooting)
- [Running your own off-target engine](#running-your-own-off-target-engine)
- [Reporting in reference coordinates](#reporting-in-reference-coordinates)
- [Limits](#limits)
- [How it knows the gref cover is exact](#how-it-knows-the-gref-cover-is-exact)
- [Two graphs, two designs](#two-graphs-two-designs)
- [The three-layer stack](#the-three-layer-stack)
- [Case study: HPRC v2.1, and a guide in the clinic](#case-study-hprc-v21-and-a-guide-in-the-clinic)
- [Layout](#layout)
- [License](#license)

## Does this apply to you?

panoff searches a pangenome graph for the off-target sites of a guide panel.
Three things have to be in hand before it will run:

* **A pangenome graph as GBZ that carries a gref.** panoff does not build one.
  `cactus-graphmap-join --gref` writes a gref, and `vg paths --compute-gref`
  adds one to a graph that has none. The paths are named `gref_*`, and
  `make_cover.sh` stops with an error if the graph has no such path. "Bringing
  your own graph" gives the commands for a graph that arrived without one.
* **The gref segs table that came with that graph.** `vg paths --gref-segs`
  writes it, and an HPRC release ships it beside the graph. It is what turns a
  hit into an assembly coordinate. The search itself runs without it; only
  `gref_report.py` needs it.
* **A guide panel**: one line per guide, `id <TAB> 20 bp spacer`, with the PAM
  left out. `make_guides.py` draws one out of a FASTA, which is what the smoke
  test does.

Sizing, so the run can be planned before it is started. On the 464-haplotype
`hprc-v2.1-mc-grch38` graph, building the cover once took 11 min and 35 GB,
and proving it exact with `tools/cover_check` took 22 min and 70 GB. After
that each guide panel costs 88 s of engine time over the 6.03 Gbp cover, and
the layers want to be on node-local disk: off shared storage the same scan
runs at 26 Mbp/s. "What it costs" gives the measurements. The 172 kbp graph in
`tests/data` runs the whole route in seconds.

panoff is a mismatch search over sequence. It does not design guides, score
them, or judge a therapy, and the scanner that ships with it counts
substitutions rather than bulges. "Limits" says what else it leaves out.

## Installing

There is no `pip install` and no `panoff` command. The tools are scripts, run
out of the checkout with `python3 -I`, which is safe because no script here
imports another. So installing panoff is cloning it; what takes work is vg.

**With vg as a release binary on PATH** you can build a cover, scan it with any
engine, and place the hits — the whole route in "Quickstart". That is a vg
1.79.0 release or later, and nothing else here needs compiling.

**With a built vg source checkout** you additionally get `tools/cover_check`,
which proves a cover holds exactly the haplotypes' windows. It links six of
vg's static libraries and reads vg's headers, neither of which a vg on PATH
gives you. `make check` and `make smoke` run either way, and name the check
they had to leave out when the checker is not there. `VG=` takes either form,
a checkout or the binary itself, everywhere in this project:

```bash
make -C tools/cover_check VG=/path/to/vg/checkout
```

`scripts/check_env.sh` and `scripts/make_cover.sh` take either form, the
checkout or the binary inside it. Start by asking what you have:

```bash
scripts/check_env.sh            # what is present, what is not
```

`check_env.sh` names every dependency, says what each one is for, and exits 0
when everything the cover route needs is present:

```
panoff dependencies:
  ok        python3                    every tool in src/panoff is a python3 script
  ok        numpy                      scan.py, locus.py and make_guides.py need it
  ok        vg                         builds the cover: make_cover.sh runs `vg paths -F` then `vg unitigs -r`
  ok        vg paths --gref-segs       the gref cover, and the segs table with its header (vg >= 1.77.0)
  ok        vg unitigs                 the junction tigs and their placements (vg >= 1.79.0)
  ok        tools/cover_check          proves a cover exact; make -C tools/cover_check VG=...
  optional  cas-offinder               a second engine; needs an OpenCL runtime, --device C on a CPU
  ok        g++                        to build cover_check, with OpenMP, zlib, zstd and libcrypto

Everything required is present.
  vg version v1.79.0 "Rooter"
```

Two rows are optional and show as `ok` here only because both are installed:
`tools/cover_check`, and `cas-offinder`, which is a second engine — the
scanner in `src/panoff/scan.py` is a working one on its own.

### Dependencies

They differ by component, and one of them is the thing most likely to stop you:

| to run | you need |
|---|---|
| `scan.py`, `locus.py`, `make_guides.py` | Python 3 and numpy |
| `compare.py`, `layers.py`, `gref_report.py` | Python 3, standard library only |
| `gref_report.py`, `verify_gref_coords.py`, `novelty.py` | Python 3 |
| `layers.py` | Python 3, and `vg view -g` to get a GFA out of a GBZ |
| the junction tigs, step 1 below | **vg 1.79.0 or later**, for `vg unitigs` |
| the gref cover and its segs table | vg 1.74.0 or later for `vg paths --compute-gref --gref-segs`; **1.77.0** for the 10-column table with a header, which `gref_report.py` reads by column name |
| `scripts/scaling_curve.sh` | `vg gbwt`, to serialize a GBZ's GBWT, drop samples from it with `-R`, and rebuild a GBZ |
| `reproduce/scaling_extract.sbatch` | **vg 1.73.0 or later**, for `vg chunk --gbz --contig` |
| `tools/cover_check` | g++ with C++17 and OpenMP, zlib, zstd, libcrypto, and a built vg checkout |
| `--engine cas-offinder` | Cas-OFFinder 2.4.1 and an OpenCL runtime |

### Which vg

**`vg unitigs` needs vg 1.79.0 or later.** It builds the junction tigs, which
are the half of the cover that carries everything the reference does not, so a
vg without it cannot build a cover at all. It was unreleased while this work
was done, and the measurements here were made against commit `c1c133af8`
(`v1.78.0-95`) of the then-unmerged `unitigs` branch. It is released as of
**v1.79.0**, so a released vg is now enough to build and scan a cover:

```bash
# A release binary, or build the tag:
git clone --recursive --branch v1.79.0 https://github.com/vgteam/vg.git
cd vg && make -j8
```

`scripts/check_env.sh` says whether the vg you have will do.

**A tig's placement is written in two places, and only one of them carries the
CIGAR.** A tig FASTA description from v1.79.0 holds the region alone —
`PATH:START-END:STRAND`, no CIGAR — while the `gr:Z` tag of the GAF that
`vg unitigs --gaf` writes holds the region and the CIGAR together. Up to vg
1.78.0 the FASTA description held both as well. The CIGAR is not decoration:
it is what turns an offset in a tig into an offset on a gref path, so without
it a window cannot be placed at all, only guessed at by assuming the tig
spells what the gref spells, which is the one thing a junction tig exists to
contradict. So `make_cover.sh` asks for the GAF and `gref_report.py` reads the
placement from it, through `--tigs-gaf`. Every vg that has `vg unitigs` writes
that tag, so one code path serves both, and the two give a byte-for-byte
identical report on the committed fixture. `--tigs` still reads a pre-1.79.0
FASTA, which is what reproduces the figures here; given a 1.79.0 description it
stops and points at the GAF instead of placing anything.

`vg unitigs` also numbers the tigs afresh on every run, and v1.79.0 numbers
them differently from `c1c133af8`: on the fixture not one of 2,155 names holds
the same sequence in both, though the set of tig sequences is identical. A tig
name is therefore a name within one run, never a stable identifier, and the
hits and the placements passed to `gref_report.py` must come from the same run.

panoff's Python never spawns `vg`; its shell scripts do. `make_cover.sh` runs
`vg paths -F -Q` and then `vg unitigs -k -r --gaf`, and `scaling_curve.sh` runs
`vg gbwt` to subset the haplotypes. Every step below names the vg command it
runs, so you can run them yourself and hand panoff the files instead.

### The Docker image

`Dockerfile` builds an image with all of it, including Cas-OFFinder against
pocl for a CPU OpenCL device, so that the second engine can actually be run:

```bash
docker build -t panoff .                        # ~30 min, almost all of it vg
docker run --rm panoff make check VG=/opt/vg
docker run --rm panoff make smoke VG=/opt/vg SMOKE_DIR=/tmp/smoke
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" -w /data panoff \
    make_cover.sh --gbz yours.gbz
```

It is 1.4 GB, runs as an unprivileged user, and its own build fails if the
self-tests do not pass. `SMOKE_DIR` has to be somewhere writable, since the
install belongs to root. **`--user` is required whenever a mounted directory
is written to**: the image runs as uid 1001 and your files are yours, so
without it every tool that writes its output fails on the mount.

On a cluster, convert the image once rather than building it per node: a docker
image belongs to the daemon that built it, so an image made on the login node
does not exist on a compute node. Singularity needs no privileges for this, and
the SIF lives on shared storage where every node can reach it.

```bash
docker save panoff:latest -o panoff.tar
singularity build panoff.sif docker-archive://panoff.tar
```

## Status

Pre-release research code, and honest about it. There is no `pip install` and
no `panoff` command yet: these are scripts, run with `python3 -I`.

`make check` runs the self-tests: a placement case for `gref_report.py`, two
conformance tests over the engine interface, and, where `tools/cover_check`
can be built, 85 runs of it against a brute-force Python implementation.
`make smoke` runs the whole route end to end on the committed fixture. Each
says what it skipped for want of a checkout, and both finish in seconds.

What to count on, and what not to:

* **The canonical hit table is the contract.** `locus.py`, `novelty.py` and
  `gref_report.py` read nothing else, so an engine that produces those columns
  drops in without touching the graph side. "What comes out" gives them.
* **A table is read by the names in its header.** `gref_report.py` finds the
  segs columns and the report's guide and window columns by name, so a changed
  layout fails loudly instead of placing coordinates in the wrong spot.
* **A tig name is a name within one run.** `vg unitigs` renumbers the tigs on
  every run, so a name means nothing outside the run that wrote it.
* **Nothing else is frozen.** There is no release and no version number, and
  the options these scripts take are what the self-tests exercise rather than
  a published interface.

## Quickstart

Six steps, in order: build the cover, draw or supply a guide panel, scan both
halves of the cover, collect the windows to place, place them, and check the
placements against the graph. A vg release binary on PATH runs all six.

```bash
# 1. the cover: the graph's own gref paths, plus junction tigs for what they
#    miss. yours.gbz must already carry gref_ paths, and the segs table that
#    came with them is step 5's input. "Bringing your own graph" has the
#    commands if yours has neither
scripts/make_cover.sh --gbz yours.gbz --out-prefix mine
#    writes mine.gref.fa, mine.tigs.fa and mine.tigs.gaf, and prints K

# 2. a guide panel: id <TAB> 20 bp spacer, one per line, PAM not included
#    (or draw one from the graph, as the smoke test does)
python3 -I src/panoff/make_guides.py mine.gref.fa -k 20 --seed 1 -o guides.txt

# 3. scan both halves of the cover with the same panel. Any engine will do;
#    this is the one that ships here. "Running your own off-target engine"
#    wires up a third-party one without writing code
python3 -I src/panoff/scan.py mine.gref.fa --guides guides.txt \
    --pam NGG --max-mm 4 -o hits.gref.tsv
python3 -I src/panoff/scan.py mine.tigs.fa --guides guides.txt \
    --pam NGG --max-mm 4 -o hits.tigs.tsv

# 4. the windows to place: guide and window, one per line, with a header.
#    Any list of (guide, window) pairs will do; these are the tig hits, which
#    are the ones gref alone cannot place
printf '#guide\twindow\n' > windows.tsv
awk -F'\t' '!/^#/{print $1"\t"$5}' hits.tigs.tsv | sort -u >> windows.tsv

# 5. put the hits in reference coordinates
python3 -I src/panoff/gref_report.py --report windows.tsv \
    --gref-hits hits.gref.tsv --segs yours.gref-segs.tsv.gz \
    --tigs-gaf mine.tigs.gaf --tigs-hits hits.tigs.tsv -o placed.tsv

# 6. check those coordinates against the graph's own haplotypes. It exits
#    non-zero if any reported coordinate does not hold the window it claims
vg paths -x yours.gbz -F -H > haps.fa
python3 -I src/panoff/verify_gref_coords.py placed.tsv haps.fa
```

**One extra step needs a built vg checkout rather than a release binary.**
`tools/cover_check` proves the cover holds every window the haplotypes hold and
nothing else, which is the point of the whole design, but it links vg's static
libraries, so it is not available to someone who installed a release binary.
When you have it, run it on the cover from step 1:

```bash
# Pass the PLAIN gbz if you have it, not the gref-bearing one: see "How it
# knows the gref cover is exact"
tools/cover_check/cover_check -k 23 yours.gbz mine.gref.fa mine.tigs.fa
```

`make smoke` runs all six steps on a real 172 kbp pangenome graph committed in
`tests/data`, in seconds. A release binary gets the six, with the cover proof
reported as skipped; a built checkout gets the extra step as well:

```bash
make smoke                        # the vg on PATH
make smoke VG=/path/to/vg         # a binary, or a built checkout
```

**K is not a free parameter.** It is the guide length plus the PAM length, 23
for a 20 bp spacer and NGG, and the same number has to reach `vg unitigs -k`,
`cover_check -k` and the scan. A junction tig carries only K-1 bases of flank,
so a cover built at one K does not hold every window of a longer one, and the
mismatch costs hits rather than raising an error. `make_cover.sh` derives K
from `--guide-len` and `--pam` so that it cannot drift.

### What a run looks like

`make smoke` on the committed chrEBV fixture, with the commands it echoes left
out. This is the whole route: build the cover, prove it, scan it, place the
hits, check the placements.

```
make_cover.sh: tests/data/chrEBV.gbz, guide 20 + PAM NGG, so K=23
[1/2] vg paths -F (the gref FASTA)
[2/2] vg unitigs -k 23 -r --gaf (the junction tigs and their placements)
[vg unitigs] gref: 21 paths, 190890 bp
[vg unitigs] 5983 unitigs, 2155 tigs, 97817 bp, 50407 23-mers, longest 523 bp, 0 unanchored

made at K=23:
  smoke.out/ebv.gref.fa   21 records, the gref cover
  smoke.out/ebv.tigs.fa   2155 records, the junction tigs
  smoke.out/ebv.tigs.gaf  where each tig lies on the gref, for gref_report.py

== is the cover exactly the haplotypes' windows?
cover_check: K=23, threads=8
cover_check: tests/data/chrEBV.gbz has 187 haplotype, 22 reference and 0 generic paths, 21 of them named gref_*, such as gref_GRCh38#0#chrEBV_15_alt
cover_check: those are the cover's own fragments, so MISSING is unchanged by them, and PHANTOM cannot see a gref fragment that no haplotype spells. Pass the graph the cover was built from to check that too.
K 23
#windows                    total    without_N       with_N
graph_windows_read         661940       661940            0
cover_windows              240835       240835            0
haplotype_distinct         180366       180366            0
cover_distinct             180366       180366            0
MISSING                         0            0            0
PHANTOM                         0            0            0
VERDICT PASS K=23 MISSING=0 PHANTOM=0 PHANTOM_SCOPE=tigs-only-graph-carries-gref

== scan the cover with a panel drawn from it
[guides] 20 drawn from 21,484 candidate sites (seed 1)
[scan] smoke.out/ebv.gref.fa: 21 records, 103 hits (pam=NGG, max_mm=4, guides=20), 190,890 bp
[scan] smoke.out/ebv.tigs.fa: 2155 records, 26 hits (pam=NGG, max_mm=4, guides=20), 97,817 bp

== place the junction-tig hits in reference coordinates
[gref] 20 gref fragments, 16 report rows (16 distinct guide/window), 110 gref hits on 16 of them

placed in gref coordinates   16 / 16 (100.0%)

tig hits, by how the window sits on its gref footprint:
         7  substitution
        13  insertion
         3  deletion
         3  both

6 distinct gref fragments, 3 source assembly contigs, 73 distinct reference intervals

== check every exact coordinate against the graph's own haplotypes
claims with a source coordinate : 34
  bases match at that coordinate: 34
  bases DISAGREE               : 0
  no subrange record contains it: 0
not checked, a deletion against the gref: 1
not checked, a insertion against the gref: 1
not checked, a substitution against the gref: 2
VERDICT: ALL MATCH
```

The last two blocks are the ones worth reading twice. `gref_report.py` placed
all 16 reported windows, and `verify_gref_coords.py` then went back to the
graph's own haplotype paths: of the placements that name an assembly
coordinate, it read back the 34 labelled `exact` and found the claimed bases
at every one. The other four are labelled by where the window sits rather than
by what the gref spells there, so there is nothing to read back. "Reporting in
reference coordinates" says what those labels mean.

## Bringing your own graph

panoff does not build a gref. A gref is a property of the graph you are given:
`cactus-graphmap-join --gref` writes one, and so does `vg paths -u`. So
`make_cover.sh` reads the `gref_` paths out of the graph and adds the junction
tigs, and that is all it does. If the graph has no `gref_` paths, it stops with
an error. Otherwise it would hand `vg unitigs` a graph with nothing to
complement and get back a tig for every window in it, which would look like a
cover while being a copy of the haplotypes.

The segs table is an input for the same reason: whoever built the gref wrote
it. An HPRC release ships the gref graph and its `gref-segs.tsv.gz` side by
side, and `gref_report.py` reads that file directly. It finds the columns by
name in the table's own header, so a changed layout fails loudly instead of
silently placing coordinates in the wrong spot. A table with no header is read
as a BED6 on the source haplotype followed by the reference interval, which is
the layout `vg paths --gref-segs` writes.

### Making a gref, if the graph arrived without one

`vg paths --compute-gref` writes both inputs at once: the `gref_` paths into
the graph, and the segs table beside it. It has to write into the graph, so it
will not take a GBZ, and `vg unitigs` will not take anything else, so there is
a conversion on each side of it. Four commands, with vg 1.79.0:

```bash
# GBZ is read-only, so compute the gref on a mutable copy of the graph
vg convert -p plain.gbz > plain.pg
vg paths -x plain.pg --compute-gref -Q GRCh38 \
    --gref-segs yours.gref-segs.tsv > gref.pg

# back to GBZ, which is what make_cover.sh, vg unitigs and cover_check read
vg convert -f gref.pg > gref.gfa
vg gbwt -G gref.gfa -g yours.gbz --gbz-format
```

`-Q` selects the reference paths to hang the gref off, by name prefix. `-l`
sets the shortest fragment kept, 50 bp by default. The table comes out with
the 10-column header `gref_report.py` reads by name, and a graph whose gref
has no fragments — a single reference path with nothing hanging off it — gives
a table that is the header alone.

Keep the plain GBZ when you do this. `cover_check` against the plain graph
reports `PHANTOM_SCOPE=whole-cover`; against the gref-bearing one it reports
`tigs-only-graph-carries-gref` and says on stderr what it could not see. "How
it knows the gref cover is exact" says why.

## What comes out

Three files from the cover build, one hit table per layer scanned, one
placement table, and a report on stderr from each step.

### The cover

`make_cover.sh` writes three files named from `--out-prefix`:

| file | what it holds |
|---|---|
| `PREFIX.gref.fa` | the graph's `gref_` paths, one FASTA record each |
| `PREFIX.tigs.fa` | the junction tigs, one record each, with the stretches of gref path the tig lies on in its description |
| `PREFIX.tigs.gaf` | the graph walk of each tig, with those same stretches and a CIGAR for each in the `gr:Z` tag |

From vg 1.79.0 a tig description names one region per stretch, in order along
the tig, as `PATH:START-END:STRAND`, 1-based and inclusive, or a bare `*` for
a tig with no base on the gref:

```
>u1 gref_GRCh38#0#chrEBV:12386-12429:+
GCAGAGACAGGCAGGGCCCCCCCCGGCAGCTGGCCCCGAGGAGGCG
```

Scan both FASTAs with the same panel. Together they spell every window of
every haplotype in the graph, and neither does alone.

### The hit table

Every engine here writes the same table, and `locus.py`, `novelty.py` and
`gref_report.py` read nothing else:

| column | what it holds |
|---|---|
| `guide` | the guide id from the panel |
| `contig` | the layer FASTA record the hit was found in |
| `start` | 0-based offset of the window in that record, forward strand |
| `strand` | which strand the protospacer and PAM were read from |
| `window` | the matched bases, as read on `strand` |
| `mismatches` | substitutions against the guide |
| `bulges` | optional; 0 when the engine is mismatch-only |

```
#guide	contig	start	strand	window	mismatches
g019	gref_GRCh38#0#chrEBV_4_alt	836	+	CAGCCGACCGGCCCCACTCCGGG	0
g002	gref_GRCh38#0#chrEBV_4_alt	778	-	GCGAGCCTGCTGTCTCAGGAGGG	0
```

`scan.py` writes one file per layer. `engine.py` takes `--layer` repeatably
and concatenates the layers' hits into one file, and reports what each engine
call cost:

```
[engine] scan on ebv.gref.fa: 0.12 s elapsed, 0.12 s of CPU, 0.99 cores
```

### The placement table

`gref_report.py` writes one row per (guide, window, placement), with the
report's own columns first and then thirteen of its own:

| column | what it holds |
|---|---|
| `layer` | which layer the window was found in: `run`, `edge`, `tig`, or several joined by `+` |
| `placements` | how many distinct gref footprints this window has |
| `gref_match` | how the window sits on this footprint: `exact`, `substitution`, `insertion`, `deletion` or `both` |
| `gref_contig`, `gref_offset` | the gref path and the 0-based offset on it |
| `source_path`, `source_start`, `source_end`, `source_strand` | the assembly contig the gref fragment was cut from, and where on it |
| `ref_contig`, `ref_start`, `ref_end` | the reference interval that fragment hangs off |
| `snarl` | the top-level snarl from the segs table |

```
#guide	window	layer	placements	gref_match	gref_contig	gref_offset	source_path	source_start	source_end	source_strand	ref_contig	ref_start	ref_end	snarl
g000	GGTCCACCAGGCCAGCCGGAGGG	tig	16	exact	gref_GRCh38#0#chrEBV_1_alt	1042	HG02145#1#JAHKSG010000727.1	47988	48011	-	GRCh38#0#chrEBV	14360	14395	>76993422>76996428
```

A window with no placement keeps its `layer`, takes a `placements` of 0, and
carries a dot in each of the eleven coordinate columns. The stderr tally
splits those rows by layer. "Reporting in reference coordinates" is about what
the columns mean and when a window has no coordinate at all.

### The cover_check report

`cover_check` prints a table of window counts and a one-line verdict, and its
exit status is the answer: 0 when the cover spells exactly the haplotypes'
windows, 1 when it does not, 2 when it could not answer. The columns split
every count by whether the window contains an N, so an N policy cannot hide in
a total. "How it knows the gref cover is exact" reads the rows.

## Troubleshooting

| what you see | what it means |
|---|---|
| `make_cover.sh: no path in ... has the prefix 'gref_'` | the graph carries no gref. "Making a gref, if the graph arrived without one" has the commands, or pass `--gref-prefix` if yours are named something else |
| `error[vg paths] --compute-gref writes paths into the graph, but ... is in a read-only format` | a GBZ was handed to `vg paths --compute-gref`. Convert it with `vg convert -p` first, as "Making a gref, if the graph arrived without one" does |
| `make_cover.sh: this vg has no 'unitigs' subcommand` | vg is older than 1.79.0. It fails here rather than four minutes in |
| `== skipping cover_check: VG names no built vg source checkout` | not an error. The six steps ran; only the proof that the cover is exact was left out. Point `VG=` at a checkout to include it |
| `Set VG to a built vg checkout` from `tools/cover_check` | the same, for the compiled checker, which links vg's static libraries |
| `FATAL: every row of ... is too short to read` | the segs table predates vg 1.77.0: seven unlabelled columns and no header. Rebuild the gref with 1.77.0 or later |
| `WARNING: skipped N of M rows ... too short` | some rows of the segs table are short. Fragments in them get no placement |
| `FATAL: ... gref fragments in ... are absent from ...` | the hits and the segs table came from different graphs. Fragment numbering is per graph, so every window would be placed against some other fragment |
| `FATAL: tig uN is in ... but not in ...` | the hits and the placements came from different `vg unitigs` runs, which renumbers the tigs each time |
| `FATAL: the placement in ... carries no CIGAR` | a v1.79.0 tig FASTA was passed as `--tigs`. Pass the run's GAF as `--tigs-gaf` instead |
| `FATAL: ... offset N+L maps to ..., outside the fragment's source interval` | the hits file and the segs table disagree about how long a fragment is |
| `FATAL: <engine> ... needs layers built with --slop N` | a bulge-capable engine over layers too narrow for it. See "Running your own off-target engine" |
| `FATAL: <engine> exited 0 and wrote no output` | the engine could not read the layer. Cas-OFFinder, for one, reads only plain FASTA and 2bit and reports nothing for anything else |
| `cover_check` reports MISSING on a cover that passed before | it is being checked at a larger K than the tigs were built with. A tig carries only K-1 bases of flank |
| `PHANTOM_SCOPE=tigs-only-graph-carries-gref` | the GBZ passed carries the gref, so PHANTOM cannot see a gref fragment no haplotype spells. Pass the plain GBZ |
| Cas-OFFinder finds no device | the default `--device G` wants a GPU driver. Build it against pocl and pass `--device C` |
| a tool in the container cannot write its output | add `--user "$(id -u):$(id -g)"`; the image runs as uid 1001 |
| `scan.py` crawls over the tigs layer | tens of millions of short records want `--pack 32000000`, which joins them into buffers before scanning |
| the whole scan runs at about a quarter of the expected rate | the layers are on shared storage. Stage them node-local; off shared storage the v2.1 cover scans at 26 Mbp/s rather than 57 to 81 |

## Running your own off-target engine

Any third-party engine can be admitted by test rather than by trust, and wired
up without writing code. `--engine external` takes a command template and a
column map, so the whole adapter is two command-line arguments. The repo ships
a deliberately awkward mock engine to show the shape — its own column order,
1-based positions, a header line, and no matched-sequence column:

```bash
# admit it by test first: nothing else should be run against an engine that
# has not reproduced the expected answer on the planted cases
python3 -I src/panoff/engine_conformance.py --engine external \
    --command 'src/panoff/mock_engine.sh {fasta} {guides} {out} {pam} {max_mm}' \
    --map 'contig=1,start=2,guide=3,mismatches=4,strand=5' \
    --start-base 1 --skip 1

# then run it over real layers
python3 -I src/panoff/engine.py --engine external --layer mine.tigs.fa \
    --guides guides.txt --command '...' --map '...' -o hits.tsv
```

`--command` placeholders: `{fasta}`, `{guides}`, `{out}`, `{pam}`, `{max_mm}`
and `{bulges}`. `--map` takes **1-based** column numbers for the canonical
fields `guide`, `contig`, `start`, `strand`, `mismatches` and optionally
`window` and `bulges`; `window` is reconstructed from the layer when the
engine does not report it. `--start-base 1` for a 1-based engine, `--skip N`
to drop header lines, `--delim` for a non-tab separator. `--keep-raw DIR`
saves each engine's own output, before the column map is applied, which is
where to look when a mapping comes out wrong.
`python3 -I src/panoff/engine.py --list-engines` names the engines that have
classes of their own.

**An engine that finds bulges needs wider junction contexts than a
mismatch-only one.** A window turns up in a junction layer only when the layer
carried enough sequence either side of the junction, and a bulge of b bases
widens the window by b. The layers measured here carry 22 bases, which is
exactly the mismatch-only requirement at K=23. Pointing a bulge-capable engine
at them loses junction windows near the ends of each context, and loses them
quietly, so three options keep the two in step:

| option | what it says |
|---|---|
| `--bulges B` | the bulge size the engine is being asked to find. The driver then needs layers carrying `22 + B` bases either side of a junction |
| `--layer-slop N` | how much the layers actually carry [22]. For the three-layer stack this is `layers.py --slop`; for a cover it is K-1, the flank a junction tig holds |
| `--allow-short-slop` | run anyway, accepting that junction hits may be missed |

Without `--allow-short-slop` the driver stops before the engine runs, naming
the slop it needed and the slop it was told the layers have.

**Cas-OFFinder** needs a binary named exactly `cas-offinder` on PATH and an
OpenCL runtime. On a machine with no usable GPU driver, build it against
[pocl](http://portablecl.org/) for a CPU device and pass `--device C`; the
default is `G` and will fail. `Dockerfile` does this. Its one semantic
difference from panoff is that it never examines a PAM position written `N`,
so panoff's adapter drops those hits rather than letting the two disagree.

The conformance test plants the cases engines actually disagree over: both
strands, a hit flush against each end of a record, a non-obvious PAM wildcard,
a near miss past the mismatch budget, N in the protospacer, in the PAM and in a
long run, text after a record's name, and a last record that ends one base into
a reverse-strand window. It computes the whole expected answer by brute force
in plain Python and requires an exact match. The brute-force pass shares no
code with the numpy scanner, so it checks that scanner too.

The N cases pin down panoff's rule. An N costs one mismatch in the
protospacer and fails every PAM position, the wildcard included. So a
protospacer with the whole mismatch budget in N is reported, and one with an
N more is not. A site with an N in its PAM is not reported either, on either
strand, and a run of N yields nothing, where an engine that lets N match
finds every guide in it.

With `--engine scan` the test also runs the scanner with `--pack`, as the
whole-genome scans run it. Packing joins records with N between them. Since
an N costs only a mismatch, a window that starts in the N before a record, or
runs into the N after one, can pass although no record spells it, and the
scanner has to drop it. The test plants records whose ends make such a window
on each strand, and requires the packed answer, with the genome in one buffer
and split over two, to equal the expected one.

Cas-OFFinder 2.4.1 was admitted this way. It passes all 30 runs over six PAMs
and five mismatch budgets, and on the gref and tigs layers of the 30-way
CHM13 chr20 graph it reports the same 1,361,665 hits as the scanner —
1,232,619 on the gref and 129,046 on the tigs — row for row over every column
the two share. Six of its conventions had to be met first, and only one of them was
something the test genome reached. Its adapter resolves the layer's path,
decompresses a gzipped layer, names each guide in a field of its own, and drops
the hits this contract excludes: a PAM position written N, which Cas-OFFinder
does not examine, and a window that runs past the end of the last record, which
it reads anyway.

## Reporting in reference coordinates

A graph coordinate is not much use to someone deciding whether a guide is
safe. `src/panoff/gref_report.py` joins reported windows onto gref coordinates
and gives each one the assembly contig and position it really lives at, plus
the reference interval it hangs off. Checked against the graph's own haplotype
paths, 6,738 of 6,745 such coordinates on HPRC v1.1 chrY and on the 30-way
CHM13 chr20 graph were exactly right and **none of those checked was wrong**.
The other 7 could not be checked, which is not the same as being wrong. All 7
sit in one chr20 path whose name claims a 33,316,536 bp subrange while the
sequence it spells is 17,592,079 bp, so the verifier skips that path instead
of comparing against unrelated bases.

It places what gref can place — 53.6% of pangenome-only windows on HPRC v1.1
chrY and 38.0% on the 30-way CHM13 chr20 graph — and names the layer for the
rest instead of guessing. A window spanning a junction is a two-locus object
and no single reference coordinate describes it honestly.

An unplaced window is not labelled `unplaced` in the table. Its row carries
the layer it was found in, a `placements` of 0, and a dot in each of the
eleven coordinate columns. `unplaced` is a key in the tally on stderr, which
splits those rows by layer: `unplaced-run`, `unplaced-edge`, `unplaced-tig`,
and a bare `unplaced` for a run given no layer inputs to tell them apart.

For a window found in a junction tig, the placement comes from the `gr:Z` tag
of the GAF `vg unitigs --gaf` writes, which gives the stretch of gref path each
part of the tig lies on and a CIGAR against it. `gref_interval()` in
`src/panoff/gref_report.py` turns that into the window's footprint on one gref
path — the path, a 0-based half-open interval, the strand, and a label for how
the window sits on it — or nothing, when no single footprint describes it. The
label reaches the table in the `gref_match` column. `exact` means the
footprint spells the window, and only `exact` licenses reading the window out
of that path; `substitution`, `insertion`, `deletion` and `both` say where the
window lies without claiming what it spells.

Two more lines appear in the stderr tally and are not labels on a footprint,
because in both cases there is no footprint to label: `no gref path under the
tig`, for a tig `vg unitigs` could not place at all, and `window spans no
single gref interval`, for a window that is all sequence the gref lacks, or
that reaches across a junction between two gref paths, or across two pieces of
one gref path that do not join up.

A footprint is an interval on a gref path, which is usually a **fragment cut
out of some assembly**, not an interval of the reference. The row reports both:
`gref_contig` and `gref_offset` name the fragment, `source_path` and
`source_start`/`source_end` the assembly contig it came from, and `ref_contig`
with `ref_start`/`ref_end` the reference interval that fragment hangs off.

## Limits

What the design and the implementation do not do. The sections after this one
give the evidence behind several of these.

* **K is fixed when the cover is built.** A junction tig carries only K-1 bases
  of flank, so a cover built for a 20 bp spacer and NGG does not hold every
  window of a longer guide or a longer PAM. Rebuild the cover at the new K:
  scanning or checking above the K the tigs were built with loses hits
  silently.
* **The search is mismatch-only.** `scan.py` counts substitutions, and
  nothing here finds bulges. An engine that does needs wider junction
  contexts than these layers carry, and `engine.py` stops rather than running
  one over layers that are too narrow.
* **A junction window has no single reference coordinate.** It is a two-locus
  object, so `gref_report.py` names the layer it was found in and leaves the
  coordinate columns empty.
* **A tig on no gref path cannot be placed at all.** The hit is found and
  reported, with the label `no gref path under the tig` where a coordinate
  would go. On HPRC v2.1 that is 128,930 tigs, 0.194% of them.
* **A tig name is a name within one run**, because `vg unitigs` renumbers the
  tigs each time. Hits and placements have to come from the same run, and
  `gref_report.py` stops when they do not.
* **panoff searches what the graph holds.** A clipped graph has had the
  sequence that does not align to its reference backbone removed before panoff
  sees it, centromeres included. "What this does not show" measures what that
  costs on HPRC v2.1: 92 Gbp of 1,397, and with it 16 targets that the
  assemblies have and the graph does not.
* **A mismatch search is not a safety assessment.** Judging a guide takes more
  than this: bulged and non-NGG sites, the chromatin of the cell type being
  edited, the delivered guide's own chemistry, and experimental confirmation
  of whatever the search proposes.
* **The whole-genome figures here come from two graphs under two designs.**
  "Two graphs, two designs" says which figure belongs to which, and they are
  not interchangeable.

## How it knows the gref cover is exact

The cover is meant to spell exactly the windows the haplotypes spell, no more
and no fewer, and `tools/cover_check` settles it rather than arguing it:

```bash
# VG is the vg source CHECKOUT, already built, not the vg binary: the link
# needs $VG/include and six static libraries out of $VG/lib.
make -C tools/cover_check VG=/path/to/vg/checkout
make -C tools/cover_check check VG=/path/to/vg/checkout   # 85 runs, ~4 s

# The cover from step 1 of the Quickstart, against the graph it came from.
tools/cover_check/cover_check -k 23 yours.gbz mine.gref.fa mine.tigs.fa
```

It builds the canonical K-windows of every GBWT path in the graph and of every
record in the cover, and reports both differences: MISSING, a window some
haplotype spells that no record does, and PHANTOM, the reverse. It exits 0 when
the sets are equal, 1 when they are not, and 2 when it could not answer.
`-h` prints the options and the default K.

**Which GBZ you pass decides what PHANTOM can catch.** A gref fragment is an
interval of a haplotype path, so a gref-bearing GBZ already spells every
window its own gref records spell: on such a graph PHANTOM can catch a
junction tig no haplotype spells, but never a gref fragment, because the
fragment vouches for itself. `cover_check` says so on stderr when it sees
`gref_` paths. Pass the plain GBZ to close that gap. The Quickstart's extra
step and `make smoke` both run against the gref-bearing fixture, so what they
prove is the stronger claim for the tigs and the weaker one for the gref; the
v2.1 case study below was run against the plain GBZ for exactly this reason.

**All 24 chromosomes of HPRC v1.1 come out 0 and 0**, with N and without —
2,940,147,249 distinct 23-windows over 25,135 haplotype paths, reproduced
exactly, plus chrM and chrEBV. Six negative controls, each predicted by string
search beforehand, give the counts predicted. The same check on HPRC v2.1 is
reported in the case study.

PASS on its own does not prove the cover is a *reduction*: dumping every path
in the graph to FASTA also passes, since that spells the same windows. Both
runs report the same `haplotype_distinct` and the same `cover_distinct` —
180,366 on chrEBV — so the verdict cannot tell a cover from a copy. The row
that can is `cover_windows`: on chrEBV, 240,835 for the real cover against
6,880,306 for the dump, which is 28x fewer windows to scan.

The check turns up two things. Checking at a larger K than the tigs were built
with gives real MISSING, because a junction tig carries only K-1 bases of
flank. And on the HPRC v1.1 cover, 12,334 tigs genome-wide lie on no gref path.
The gref cannot place such a tig, so `vg unitigs` marks it with a `*` where
the placement would go — `*:<length>I` in the GAF and in a pre-1.79.0 FASTA
header, bare in a 1.79.0 one — and `gref_report.py` gives a hit that lands in
one the label `no gref path under the tig` in place of a footprint. The hit is
found, but it is reported without a coordinate. The v2.1 figure is 128,930, in
"What this does not show".

## Two graphs, two designs

The measurements below were made on two graphs, under two layer designs. They
differ in the graph, in the number of haplotypes the graph holds, and in the
layers the graph is reduced to. They are not two measurements of the same
thing, and a figure from one column does not belong beside a figure from the
other:

| | three-layer stack | gref + tigs cover |
|---|---|---|
| graph | HPRC v1.1, clipped | HPRC v2.1 (`hprc-v2.1-mc-grch38`), clipped |
| haplotypes | 88 | 464 |
| layers | reference, runs, edges | gref, tigs |
| built with | `layers.py`, plus the reference path | `vg paths -F` + `vg unitigs -r`, driven by `scripts/make_cover.sh` |
| size of the reduction | 7.778 Gbp | 6.03 Gbp |
| reduction factor | 31.9x | 216x |
| size against GRCh38 alone | 2.51x | 1.95x |
| measured engine time against GRCh38 | not reported | 2.3x |
| recall | 100.000% at chromosome scale; genome-wide completeness is structural | 100.000%, against the graph's haplotype paths |
| described in | "The three-layer stack" | "Case study: HPRC v2.1, and a guide in the clinic" |

Note which rows are comparable. The two size ratios are both bases against
GRCh38's bases. Only the v2.1 column has a timing, and its 2.3x is larger than
its 1.95x size ratio because the tigs layer's 66 M records cost time that bases
alone do not predict. Reading 2.51x as a runtime, or setting it beside 2.3x,
compares a file size with a measurement.

One measurement crosses the columns. `tools/cover_check` was also run on a
gref + tigs cover of HPRC v1.1, and "How it knows the gref cover is exact"
reports the result. This document gives no reduction factor and no cost for
that cover.

Both the reduction factor and the cost multiple depend on how many haplotypes
the graph holds, since the cover's tigs layer grows roughly as the square root
of that count while brute force grows with the count itself. "How it scales
with the panel of haplotypes", in the case study, gives the measured growth
law. The cost multiple depends as well on whether the graph is clipped: "The
three-layer stack" gives both figures for the stack, and "What this does not
show" says what clipping means for the cover.

## The three-layer stack

This section and its subsection are about the three-layer design, which
`layers.py` builds. Everything above, and the case study below, use the
gref + tigs cover instead.

On the **clipped** HPRC v1.1 graph (44 samples, 88 haplotypes) the whole-genome
stack is **7.778 Gbp — 31.9x less sequence than scanning the 247.9 Gbp of
haplotypes, and 2.51x the size of GRCh38 alone**. That 2.51x is a ratio of
bases; the stack was not timed against a GRCh38 scan the way the v2.1 cover was
in "What it costs".

Completeness here is **structural, not measured**. A run and the reference path
are each emitted as one contiguous string, so any 23 bp window contained in one
of them is a substring of it, whatever adjacencies it crosses on the way. That
leaves the windows that cross out of a run or off the reference, and each of
those spans an adjacency with at most 22 bp on either side, which is what the
44 bp context around that adjacency holds. A window that spans only reference
adjacencies is in the reference FASTA, provided the reference takes those
adjacencies one after another along its own walk.

Two things make that argument exact, and both were left unstated until they
were checked:

* **The reference visits each node at most once.** Otherwise the reference can
  hold two adjacencies that it never takes in a row, and a window crossing
  both is in no layer: both adjacencies are reference adjacencies, so no
  context is emitted for either, and both nodes are reference nodes, so no run
  is emitted either. A 22 bp node, a 1 bp node and a 22 bp node, with the
  reference walking `>1>2>2>3` and a haplotype walking `>1>2>3`, puts 20 of
  that haplotype's 23 windows in neither layer. The premise holds on every
  graph measured here: each of the 25 `layers.py` build logs — one per
  chromosome, plus one for the remaining contigs — reported as many reference
  nodes as reference steps, and as many distinct reference adjacencies as
  steps minus walks. chr1 is 1 walk, 3,681,953 steps, 3,681,953 nodes and
  3,681,952 adjacencies; the log for the remaining contigs is 155 walks,
  60,371 steps, 60,371 nodes and 60,216 adjacencies. `layers.py` now compares
  steps against nodes itself and warns when they differ, so a graph that
  breaks the premise says so rather than losing windows quietly.
* **"Substring" means up to reverse complement.** A haplotype traversing a
  node backwards spells the reverse complement of what a layer record holds,
  and the window is found because the scan reads both strands, not because the
  record contains it letter for letter.

The measured 100.000% figures below check the implementation against that
argument. They are not the argument, and none of them is genome-wide.

The stack is three FASTAs. `layers.py` builds the two that need building, with
`--runs-out` and `--edges-out`; the reference layer is the reference path
itself, which `vg paths -x g.gbz -F -S GRCh38` writes:

| layer | what it holds | from |
|---|---|---|
| reference | the reference path, unchanged | `vg paths -F -S` |
| runs | maximal node-disjoint stretches of non-reference nodes | `layers.py --runs-out` |
| edges | 44 bp of context around each adjacency a non-reference walk takes and the reference does not | `layers.py --edges-out` |

`layers.py` takes the same K as `-k`, and refuses a `--slop` below K-1 or a
`--min-run` above K, because either one silently drops windows: the first
leaves a junction context too short to hold a window that crosses it with K-1
bases on one side, and the second throws away a run that is shorter than
`--min-run` but still long enough to hold whole windows of its own.

The edge layer is the one that matters and the one a naive approach omits. It
covers windows that straddle a junction between two nodes. It is not every
edge of the graph: an edge no path takes carries no window, and an adjacency
the reference itself takes is covered by the reference FASTA, so the layer
holds the adjacencies that are left. One context per distinct 44 bp string, so
a junction many haplotypes cross is emitted once. On the clipped
graph it carries 58.8% of the stack while the non-reference sequence itself
carries 1.3%; on a `.full` graph the proportions reverse, because the run layer
is pure non-reference node sequence and a `.full` graph holds far more of it —
the 101.26 Mbp against 5.91 Mbp quoted below, on chr20.
Scanning the reference plus the run layer alone reaches 99.897% of targets on
chrY and 99.673% on chr22, leaving 16 and 30; the junctions close the rest.
Scanning the reference plus the gref fragments the run layer replaced reaches
only 97.0% and 84.2%, which is why the stack carries runs rather than
fragments. Both are HPRC v1.1.

The layer carries each junction twice where two haplotypes cross it in
opposite directions, because a context and its reverse complement are
different strings and the scan would find the window from either. On the
committed fixture that is 902 of 6,396 contexts and 39,652 of 280,793 bases,
14.1% of the layer either way. `layers.py` reports that count on every run,
and `--dedupe-rc` drops them; every figure quoted here was measured without
it, so the edge layer could be about a seventh smaller than these numbers say.

The stack has two headline figures for one graph, and the one to quote is the
reduction factor, not the multiple of a reference scan. The reduction holds
whichever graph you start from: 31.9x on the clipped graph, ~20x on a
`.full` one. The multiple of a reference scan does not. It is 2.51x clipped and
roughly 23x on `.full`, because 94.2% of a `.full` graph's non-reference
sequence is absent from the clipped graph (101.26 Mbp against 5.91 Mbp on
chr20) and the run layer emits nearly all of it. Never pair a cost figure with
a recall figure measured on the other graph.

Of the four figures in that paragraph, only the 31.9x and the 2.51x are
whole-genome measurements. The two `.full` figures, ~20x and roughly 23x, are
projections from the chr20 ratio, which is why they are written as approximate.
No whole-genome `.full` stack has been built.

### How it knows the reduction is lossless

Three independent checks all come out at 100.000%, and one of them is not
circular. Each is at chromosome scale rather than genome-wide, because ground
truth has to be materialized from every haplotype the graph holds — 247.9 Gbp
of it from the graph's own paths, and the whole assembly set in the one check
that goes outside the graph. Neither was affordable genome-wide. The three are:

- chrY (17 samples) and chr22 (44 samples), against ground truth materialized
  from the same graph
- a 30-way chr20 graph built by a different pipeline, CHM13-based
- **chr20 against the 30 original assembly FASTAs** — ground truth that never
  passed through the graph being tested

The third separates two failures that a naive comparison multiplies together:
loss in the reduction, and loss in building the graph. The reduction is
lossless on both the clipped and the `.full` chr20 graph; the only loss in the
chain is graph construction clipping, which costs 3.9% of targets on the
clipped graph and nothing on `.full`. That `.full` result is the three-layer
stack on chr20; no `.full` graph has been checked with a gref + tigs cover.

## Case study: HPRC v2.1, and a guide in the clinic

The point of the cover is that scanning it answers the question you would
otherwise have to scan every haplotype to answer. That is a claim about a real
graph, so here it is on one: `hprc-v2.1-mc-grch38`, 462 haplotypes and two
references, 464 in all, with its gref and segs table as the release ships them.
Counts of 464 elsewhere in this case study are that total.

Every figure in this case study is for the gref + tigs cover of that graph.
None of them is for the three-layer stack, and none is for HPRC v1.1.

The panel is the guide `CTAACAGTTGCTTTTATCAC`, the BCL11A +58 enhancer spacer
of exagamglogene autotemcel, plus three decoys: `reproduce/panel.bcl11a.txt`,
digest `51a565fa803f06eb`. The search is NGG with up to 4 mismatches, so K=23.

This panel is a worked example of what the cover finds, not an assessment of
the therapy. Judging a guide's safety takes more than a mismatch search: bulged
and non-NGG sites, the chromatin of the cell type being edited, the delivered
guide's own chemistry, and experimental confirmation of whatever the search
proposes. None of that is here. What is here is whether a search over this
cover reaches sites that a search over GRCh38 alone does not.

### The cover is 216x less sequence, and loses nothing

| | records | sequence |
|---|---|---|
| `v21.gref.fa` | 158,648 | 3,359,161,622 bp |
| `v21.tigs.fa` | 66,365,084 | 2,675,551,262 bp |
| the graph's haplotype paths | 53,150 | 1,305,008,376,391 bp |
| the original assemblies | — | 1,397,076,308,553 bp |

`tools/cover_check -k 23` was run against the **plain** GBZ, not the
gref-bearing GBZ that `scripts/make_cover.sh` consumes, so that PHANTOM can see
a gref fragment no haplotype spells. It took 22 min and 69.6 GB, and
reported `MISSING 0`, `PHANTOM 0`, and `haplotype_distinct` equal to
`cover_distinct` at 3,051,175,169 windows.

Then one engine, Cas-OFFinder 2.4.1 on CPU, was run over three sets of
sequence: the cover, the graph's haplotype paths, and the original assemblies.
The table compares them in pairs:

| | targets | missed | recall |
|---|---|---|---|
| cover vs the graph's haplotype paths | 1,692 | 0 | **100.000%** |
| the graph's paths vs the assemblies | 1,708 | 16 | 99.063% |

The first row is the reduction, and it is set equality rather than
containment: the cover reports 1,692 targets, the haplotype paths report the
same 1,692, nothing missed and nothing extra, at every mismatch count from 0
to 4. Eighty-eight seconds of engine time on 6.0 Gbp gives the answer that 1.3
Tbp gives. The 216x is that 1.3 Tbp of haplotype paths over the cover's 6.03
Gbp; against the assemblies instead it would be 231x.

The second row is a different quantity and must not be multiplied into the
first. It is sequence the assemblies have and the graph does not, because the
graph clips: 92 Gbp of the 1,397, and with it 16 targets. Containment the
other way is exact — **0** graph targets absent from the assemblies — so the
graph invents nothing.

All 16 are clipped sequence, and that was checked rather than inferred from the
counts. Each target was placed in a carrier's own assembly by exact 23-mer
search on both strands, which found 21 placements, and every placement was then
tested against the intervals the graph keeps. A clipped contig survives in the
graph as several paths named `sample#haplotype#contig#start`, so each path's
name and length together give one kept interval. The test is containment of all
23 bases, because a window that straddles a clip boundary is split between two
fragments and spelled by neither.

All 21 placements fall outside every kept interval: 7 sit on contigs the graph
drops whole, 2 inside interior clip gaps of 340,996 bp and 2,808,429 bp, and 12
either past the end of every kept fragment on their contig or more than 5 Mbp
from the nearest one. So none of the 16 is a cover
defect, and a `.full` graph, which is this same construction before the
clipping step, holds all of it.

One of the 16 is carried by 449 of 464 assemblies. It is the clearest case, and
it is not a rare allele at all. It lies in the acrocentric short arms, at CHM13
chr13:9,661,127, chr14:3,135,811 and chr15:5,020,574, where the graph's first
kept base is 17,624,062, 12,715,808 and 20,020,397 respectively. GRCh38 has
almost no acrocentric short-arm sequence to anchor against, so a
GRCh38-backboned clipped graph removes the whole region by construction. That
is how a target can be present in 449 assemblies and in none of the graph's
paths.

### The off-target that is not in the reference

rs114518452 (chr2:210,530,659 G>C) changes GRCh38's `GCA` to `CCA`, which on
the minus strand turns the PAM `TGC` into `TGG` and creates a 3-mismatch site
for this guide. GRCh38 cannot spell it: its own base leaves no PAM there.

The cover carries it in one 45 bp junction tig, the modal shape, with the
substitution 22 bases in. This was built with `c1c133af8`, so the placement is
in the FASTA description; the `gr:Z` tag a 1.79.0 cover carries holds the same
string, and `u32063563` is that run's name for the tig, not a stable one:

```
>u32063563 gref_GRCh38#0#chr2:210530637-210530681:+:22=1X22=
CCTAAGGTGGTAGTCGTGAGTGCCAGTGATAAAGGCAGCTGTTAA
```

It appears **0 times in the gref layer and once in the tigs layer**, and
across all 464 haplotypes it is carried by exactly six, one haplotype each:
HG01960, HG02109, HG02486, HG02630, HG03540, NA19835. Those are the six the
release VCF calls heterozygous for the variant (AC=6, AN=463, so the VCF
genotypes one haplotype fewer than the graph holds). The graph's own
paths and the original assemblies agree on all six without being told to.

So a scan of the reference reports nothing at this locus, and a scan of the
cover reports the site, the carriers, and — through the placement string —
chr2:210,530,659 with a single substitution.

### Running it

The image pins everything that matters, vg included:

```bash
docker build -t panoff:latest .        # vg v1.79.0, Cas-OFFinder 2.4.1
```

"The Docker image" says how to convert it for a cluster, where a docker image
built on the login node does not exist on a compute node.

Task lists come from the Minigraph-Cactus seqfile the graph was built from, so
the sample sets cannot drift. Give `--substitute` a local copy of anything the
seqfile names in an object store, and check it is the same assembly:

```bash
python3 -I reproduce/make_tasks.py --seqfile hprc-v2.1-mc-grch38.seqfile \
    --substitute substitute.tsv -o tasks.asm.tsv
python3 -I reproduce/make_tasks.py --seqfile hprc-v2.1-mc-grch38.seqfile \
    --graph --path-stats path-stats.tsv -o tasks.graph.tsv
sbatch --array=1-464%32 \
    --export=ALL,WD=$PWD,TASKS=tasks.asm.tsv,ENGINE=cas-offinder,GUIDES=$PWD/wg.guides.txt \
    reproduce/truth.sbatch
```

Export `GUIDES` explicitly. Left out, `truth.sbatch` falls back to
`$WD/wg.guides.txt`, the whole-genome panel of this case study, which is not in
the repository; `make_guides.py` draws a fresh panel, and `panel.bcl11a.txt`
holds the clinical one.

Run every arm with the same engine. Two engines differ at the edges of what
each accepts, and running one on one arm and another on the other measures the
tools against each other while calling the result a property of the graph.

### What it costs

These are costs per guide panel, which is what you pay every time you screen a
guide. They are for the gref + tigs cover of HPRC v2.1, measured on one node
and one disk, with every layer staged local first and Cas-OFFinder 2.4.1 on
CPU:

| layer | sequence | records | engine | rate |
|---|---|---|---|---|
| GRCh38 alone | 3,099,922,541 bp | 195 | 38.6 s | 80.3 Mbp/s |
| `v21.gref.fa` | 3,359,161,622 bp | 158,648 | 41.6 s | 80.8 Mbp/s |
| `v21.tigs.fa` | 2,675,551,262 bp | 66,365,084 | 46.8 s | 57.2 Mbp/s |

So the cover costs **2.3x** a reference scan: 88.3 s against 38.6 s of engine
time, or 94 s against 40 s by the clock.

The 2.3x is two factors, and they are worth keeping apart because they scale
differently. The cover is 6.03 Gbp against GRCh38's 3.10 Gbp, so **1.95x of it
is bases alone**; the remaining 1.18x is the tigs layer's record count.

Record count is nearly free until it is not. The gref layer is the free part:
158,648 records against GRCh38's 195, and it still runs at GRCh38's rate per
base, 80.8 against 80.3 Mbp/s. The tigs layer is not. 66 million records cost
29% of throughput, about 205 ns each, which is the whole of the gap between
its 57.2 Mbp/s and the other two. Measure this on node-local disk: off shared
storage the whole thing runs at 26 Mbp/s and the I/O wait hides the per-record
cost entirely.

Against scanning the haplotypes instead, measured over all 464: the graph's own
paths cost 19.6 core-hours and the assemblies 13.3, against the cover's 88
seconds of engine time. Dividing those gives **800x** for the graph arm and
540x for the assembly arm, or about 300x for the graph arm counting only search
time. Extraction is what separates the first two figures from the third,
because the brute-force route also pays to materialize each haplotype — and
`vg paths` is 65% of a graph task's runtime, more than twice what gunzip costs
the assembly arm.

Read those ratios with two things in mind. They put core-hours over elapsed
seconds, and **the cover run's core count was not recorded**. The brute-force
arms were pinned: each ran under `#SBATCH --cpus-per-task=1`, which
`reproduce/truth.sbatch` still carries. Nothing pins the cover run. panoff
invokes Cas-OFFinder as `cas-offinder <guides> <device> <out>` with the
environment it inherits, passing no thread argument and setting no thread
variable, and no script or log for that 88 s run survives to say what the
device gave it. So an engine that spread those 88 seconds over several cores
would make these ratios proportionally smaller, and nothing here rules that
out. `engine.py` now times each engine call and reports its CPU time beside its
elapsed time, so any rerun states the core count itself; pinning it with
`taskset -c 0` makes the comparison exact. Until one is rerun, read 800x, 540x
and 300x as ratios of core-hours to wall seconds, not as single-core
speedups. And 88 s is the cover's engine
time, not its end-to-end time, which is 94 s and would give 750x for the graph
arm.

One-time costs, per graph rather than per panel: the cover build took 11 min
and 35 GB, and `cover_check` 22 min and 70 GB. Each assembly task needs 7.5 GB,
each graph task 13.3 GB.

### How it scales with the panel of haplotypes

**The cover grows as about the square root of the haplotype count, so the
advantage over brute force widens with every haplotype added.** That is the
result; the rest of this section is how it was measured and what the figure
does not cover.

The 2.3x is a figure at 464 haplotypes, with this cover's density. It is not a
constant, so a growth law is a better claim to quote than any figure taken at
one haplotype count. This is a separate matter from the advice in "The
three-layer stack", which is about which of two figures to quote for one graph.

`scripts/scaling_curve.sh` builds a cover from a random subset of a
chromosome's haplotypes, and `reproduce/scaling_analyse.py` fits the curve. The
points are 5, 12, 25, 50 and 100 samples plus all 231, with three draws at each
of the first four. The experiment was run on chr20 and repeated on chr6, to
show that the shape is not one chromosome's.

The gref never grows. It is the same in every subset, because it is an input
rather than something panoff builds. Only the tigs layer grows, and it grows
about as a square root:

| | tigs bases | tigs records |
|---|---|---|
| chr20 | haps^0.461 ± 0.018 | haps^0.501 ± 0.019 |
| chr6 | haps^0.433 ± 0.014 | haps^0.455 ± 0.014 |

Fit the individual draws, not the per-count means. Which haplotypes get drawn
changes how much junction sequence they contribute, and that scatter is a real
property of the quantity, not measurement error. Averaging it away understates
the standard error about fivefold, which is enough to turn two chromosomes that
agree into two that appear to differ. Fitted properly, the two chromosomes agree
at 1.3 sigma on tigs bases and 1.9 on tigs records. That is consistent with the
growth law being a property
of the method rather than of one chromosome. But two chromosomes of one graph
are the whole of the evidence for it, so treat it as a working assumption.

All four intervals sit far below 1.0, which is the point, since brute force
grows as haps^1.0. A single power law is still an approximation: refitting only
the points at 103 haplotypes and above — the top three of the six, since 50
samples is 103 haplotypes — gives a shallower slope for tigs bases, 0.446 on
chr20 and 0.410 on chr6.

**The cost does not inherit that exponent**, because the per-record term is not
constant either. Fitting 32 single-chromosome layers gives
`time = 0.775 s + bases / 81.0 Mbp/s + records × (48.4 ± 8.7 ns)` at R² 0.996, and
within one chromosome the record term is linear (exponent 1.12, interval
0.80–1.44). That model predicts the whole-genome GRCh38 and gref layers to
+1.2% and +1.7%, and under-predicts the tigs layer by 20.8%, which is 9.8 s
unaccounted over 66.4 M records.

So the per-record cost itself grows with the record count: about 48 ns over the
fitted layers and about 200 ns at 66 million, roughly as `records^0.5`. Fitting
those two gives `records^0.48`, so total record cost goes as `records^1.48`,
and with chr20's tigs records at `haps^0.50` that is `haps^0.74`. On chr6, whose
records grow as `haps^0.455`, the same arithmetic gives `haps^0.67`.

Two cautions on that exponent, because it carries the rest of the section. It
rests on two aggregate points, and a slope through two points says nothing
about the shape between them: the fit covers layers of 5,130 to 3,598,501
records, and the whole-genome tigs layer sits more than an order of magnitude
beyond the top of that range, so applying `records^0.48` at any other count is
extrapolation. And the ~200 ns is not independently confirmed. The ~205 ns read
off the throughput gap in "What it costs" comes from the same 46.8 s tigs
measurement by different arithmetic, so the two agreeing says the arithmetic is
consistent, not that the figure has been reproduced.

A tension worth naming: within one chromosome the record term is linear — the
1.12 exponent above, interval 0.80–1.44 — while `records^1.48` across scales
sits just outside that interval. The two are measuring different things. Within
a chromosome the layers share a density, so only the count varies; across the
whole genome the tigs layer is both far larger and far denser, and the extra
cost per record is what the cross-scale exponent absorbs. Nothing yet separates
those two effects.

The advantage over brute force still widens with every haplotype added, since
0.74 < 1.0. But it widens as `haps^0.26` on chr20, or `haps^0.33` on chr6, not
as the `haps^0.5` that the sequence reduction alone would suggest. Those are
asymptotic margins that take the record term as the one setting the pace: the
gref term does not grow at all and the bases term grows only as `haps^0.46`, so
at the counts measured here those two still carry some of the cost. Quote the
sequence reduction and the cost multiple as two different things, and do not
read the second off the first.

### What this does not show

The panel is four guides. It is enough to test the prediction the case study
was built around, and far too small to say how often a pangenome adds an
off-target in general.

The `exact` label, which "Reporting in reference coordinates" defines, is
reachable for a tig window at K=23 — 4,585 pure-match runs in the layer are
long enough to hold one, the longest 87 bp — so a tig hit is not always a mere
footprint. The longest such run on a reverse-strand segment is 22, exactly
K-1: at this K no window is spelled exactly by a reverse-strand segment, and
at a shorter K some would be.

**The tig placements in this case study were produced before two defects in
`gref_report.py` were fixed, and were not recomputed.** Both are in how a tig
window is turned into one gref interval, and
`src/panoff/gref_report_conformance.py`, which `make check` runs, now holds a
placement case with a known answer for each of them:

* A window reaching across two pieces of one gref path was reported as a
  single interval spanning both, labelled `deletion`. It is a two-locus
  object, and it now gets no coordinate and the tally line `window spans no
  single gref interval`. On the committed fixture this changes 44 of 50,407
  tig windows: 22 in tig `u463`, each reported as a 21,504 bp deletion, and 22
  in `u2030`, where the two pieces are on opposite strands of one path.
* The strand a window was read off the tig was reported as its strand on the
  gref, without composing it with the strand of the placement segment. A
  window on a `-` segment was therefore reported on the wrong strand of the
  source assembly, and two tigs placing one window at one locus looked like
  two placements. On the fixture, 47 windows sit on a `-` segment.

Both sit in the branch that places a hit in a tig, which a report run without
`--tigs` never enters, so no v1.1 figure here can reach them: those reports
place hits in the run and edge layers, from the segs table.

The case study quotes one tig placement, the rs114518452 record above. Both
versions of `gref_report.py`, run over that tig — its FASTA record as printed
there, read with `--tigs`, its hit from the saved cover scan, and the
release's segs table —
write the same row: `gref_GRCh38#0#chr2` offset 210,530,658, `substitution`,
one placement. The tig carries a single placement segment on the `+` strand,
so there is nothing to join and the strand composition is the identity. The
other 990 tig hits of that scan are quoted nowhere, and their placements
cannot be recomputed, because a placement lives in the tig's FASTA
description and that FASTA is gone. The one footprint count the case study
does quote — that no hit landed in a tig gref cannot place — is settled when
the placement field is read, before either defect.

128,930 tigs (0.194%, 0.125% of the layer's bases) lie on no gref path at all.
`vg unitigs` marks each one with a `*` where the placement would go, and a hit
in one gets the label `no gref path under the tig`
instead of a reference coordinate. This panel put no hit there, but it expected
only 0.4, so that is chance and not evidence.

1,555 tigs (0.0023%, 21,166 windows) spell exactly what the gref spells, so
`vg unitigs -r` is not excluding by sequence alone. The cover stays lossless
and sound; it carries a little it did not need to.

**There are no centromeres here outside GRCh38's own.** Every number in this
case study is from the clipped graph, `hprc-v2.1-mc-grch38.gbz`, and clipping
removes what does not align to the GRCh38 backbone. GRCh38 itself comes through
whole — 195 paths, not one of them fragmented, exactly 3,099,922,541 bp — and
its centromeres are synthetic alpha-satellite models rather than assembled
sequence. Every other assembly loses its centromeres.

Even CHM13, which this graph holds with reference sense and which has real T2T
centromeres, keeps only 2,844,332,481 bp in 97 fragments: clipping splits its
contigs, so its reference-sense paths number 97 across all of them. On every
chromosome its largest clip gaps are the centromere and the satellite flanking
it: 32.0 Mbp at chr9:44,972,986–76,978,318, 15.4 Mbp at
chr1:126,946,891–142,384,688, and 12.6 Mbp at chr16:39,562,802–52,173,465.
chr13 and chr15 are held as a single fragment each, starting only at 17,624,062
and 20,020,397.

Averaged over all 464 haplotypes, it is 3.01 Gbp of assembly against 2.81 Gbp
of graph path, so about 198 Mbp is clipped per haplotype. That is the 92 Gbp of
the 1,397 given above, 6.6%.

That bounds what the case study measures. The 100.000% is recall against this
graph's haplotype paths, which is exactly what the reduction claims and all it
claims. The 2.3x is the cost of covering a pangenome whose satellite content
was already removed before panoff saw it. A `.full` graph would change the
second a great deal, because the tigs layer would have to emit nearly all of
the sequence the clipped graph drops. It would leave the first unchanged on the
evidence available, and that evidence is indirect: it is the three-layer stack
being lossless on `.full` chr20, not a gref + tigs cover of any `.full` graph.
Guides targeting pericentromeric or
acrocentric sequence are not screened by this run at all.

## Layout

```
Makefile              make env / check / smoke / cover_check
Dockerfile            an image with panoff, a unitigs-capable vg, Cas-OFFinder
scripts/
  make_cover.sh         gref-bearing GBZ -> gref + tigs cover, deriving K
  scaling_curve.sh      one cover from a random subset of the haplotypes
  check_env.sh          which dependencies are present, and what each is for
src/panoff/
  layers.py             the reduction: the run and edge layers, from a GFA
  scan.py               the scanner: a FASTA and a guide panel -> a hit table
  make_guides.py        draw a guide panel out of a FASTA
  engine.py             run any engine behind one hit-table contract
  engine_conformance.py admit an engine by test
  mock_engine.sh        a deliberately awkward engine, to exercise that path
  locus.py              collate hits across layers into pangenome-only loci
  novelty.py            which reported loci the reference does not carry
  gref_report.py        put reported windows in reference coordinates
  gref_report_conformance.py  a tig placement with a known answer
  verify_gref_coords.py check those coordinates against the graph's haplotypes
  compare.py            recall and precision against a ground-truth table
tests/data/           small real gref-bearing graphs: chrM (36 KB, no segs
                      table) and chrEBV (200 KB, with its segs table)
tools/cover_check/    C++ checker for a gref + tigs cover, with its own tests
reproduce/            drivers for the whole-genome build, the cluster truth
                      runs, and the cover-growth curve
```

Defaults worth knowing, since they are what the measurements used: `--pam NGG`,
`--max-mm 4`, `--guide-len 20`, and `layers.py --ref-sample GRCh38`. The last
is wrong for the CHM13-based graph described above, where it has to be passed
explicitly.

The numbers in this README were measured on graphs far too large to ship, so
they are reported without the tables behind them. What this repository holds is
the tool that produced them, a fixture small enough to check it against, and
`reproduce/`, which names the driver each measurement was run through.

Each `reproduce/` driver names its work directory in a variable of its own and
finds code through `$PANOFF`. `truth.sbatch` reads `$WD`, which defaults to the
directory the job was submitted from. `scaling_extract.sbatch` and
`scaling_curve.sbatch` read `$W`, which has no default and must be exported.
The drivers are run from the directory holding the data, never from the
checkout, and they write nothing into it.

They cover both routes, in three groups:

- The **whole-genome layers** measurement, which is the three-layer stack on
  HPRC v1.1: `split_gfa.py`, `ranges.py`, `build_wg.sh`, `scan_wg.sh` and
  `report_wg.py`. Each expects its work directory already laid out by the step
  before it: `split_gfa.py` writes the `split/` buckets that `build_wg.sh`
  reads, and `build_wg.sh` writes the `wg_layers/` that `scan_wg.sh` reads.
- The **cluster truth sets** of the v2.1 case study, the two links kept
  separate: `truth.sbatch`, `make_tasks.py`, `scan_asm.sh`,
  `shard_from_hits.py`, `collate_truth.py`, `gaf_to_refp.py` and
  `panel.bcl11a.txt`.
- The **cover-growth curve** behind "How it scales with the panel of
  haplotypes": `scaling_extract.sbatch`, `scaling_curve.sbatch`,
  `scaling_points.tsv` and `scaling_analyse.py`, with
  `scripts/scaling_curve.sh`.

Neither graph is shipped or downloaded by this repo. For anything you can run
in seconds, use the Quickstart instead.

## License

MIT. See `LICENSE`.
