# Check a panoff clone, and build the one compiled tool.
#
#   make env                 # which dependencies are present
#   make check               # the Python self-tests
#   make check VG=~/dev/vg   # those, plus cover_check and its 85 runs
#   make smoke               # the whole route, on the graph in tests/data
#   make smoke VG=~/dev/vg   # that, and prove the cover is exact as well
#   make cover_check VG=...  # just build the checker
#
# VG names either a vg binary or a built vg source checkout holding one, the
# two forms scripts/make_cover.sh and scripts/check_env.sh already accept.
# Unset, the vg on PATH is used.
#
# Only tools/cover_check needs the checkout rather than a binary: it links vg's
# static libraries out of $(VG)/lib and its headers out of $(VG)/include. So
# `make check` and `make smoke` run without it and say what they skipped.
#
# Every route through the cover needs a vg that has `vg unitigs`, which arrived
# in vg 1.79.0. README.md says where to get it.

VG ?=
# The vg to run. A checkout holds its binary at bin/vg; anything else is taken
# for the binary itself. Guard on VG being set, or an unset VG would look for
# the binary at /bin/vg and find an unrelated one on some systems.
VGBIN = $(if $(strip $(VG)),$(if $(wildcard $(VG)/bin/vg),$(VG)/bin/vg,$(VG)),vg)
PY = python3 -I
PANOFF = src/panoff
CHECKER = tools/cover_check/cover_check
# When is cover_check available? Either its binary is already built -- which is
# how the container ships it, with none of vg's static archives beside it -- or
# VG names a checkout carrying the headers and libraries it links. Anything
# else, such as a release binary, cannot produce it.
HAVE_CHECKER = $(strip $(if $(wildcard $(CHECKER)),yes,\
    $(if $(strip $(VG)),$(if $(wildcard $(VG)/include),yes))))
SMOKE_CHECKER = $(if $(HAVE_CHECKER),$(CHECKER))
# A guide is 20 bases and NGG is 3, so every window is 23. The same number has
# to reach vg unitigs -k and cover_check -k, or windows go missing.
K = 23
# A graph that already carries a gref cover, and the segs table that came with
# it. panoff takes the gref as given, so a graph without one is not an input it
# can use, and the segs table is written by whoever built the gref.
FIXTURE = tests/data/chrEBV.gbz
FIXTURE_SEGS = tests/data/chrEBV.segs.tsv
SMOKE_DIR = smoke.out

.PHONY: all env check check-python check-cover_check smoke clean

all: check

env:
	scripts/check_env.sh

# The two Python self-tests. The first admits the built-in scanner, the second
# the no-code adapter path, through the mock engine that ships with it.
check-python:
	@echo "== conformance: a tig hit placed on the gref"
	$(PY) $(PANOFF)/gref_report_conformance.py
	@echo "== conformance: the built-in scan engine"
	$(PY) $(PANOFF)/engine_conformance.py --engine scan
	@echo "== conformance: an outside engine through --engine external"
	$(PY) $(PANOFF)/engine_conformance.py --engine external \
	    --command '$(CURDIR)/$(PANOFF)/mock_engine.sh {fasta} {guides} {out} {pam} {max_mm}' \
	    --map 'contig=1,start=2,guide=3,mismatches=4,strand=5' \
	    --start-base 1 --skip 1

# No prerequisites, so an image that ships the binary without vg's static
# archives does not try to relink it.
$(CHECKER):
	$(MAKE) -C tools/cover_check VG=$(VG)

cover_check: $(CHECKER)

check-cover_check: $(CHECKER)
	@echo "== cover_check against a brute-force Python version"
	$(MAKE) -C tools/cover_check check-only VG=$(VG)

ifeq ($(HAVE_CHECKER),)
check: check-python
	@echo
	@echo "Python self-tests passed. tools/cover_check is not built, and a vg"
	@echo "release binary cannot link it. Set VG to a built vg checkout to add it"
	@echo "and its 85 runs: make check VG=~/dev/vg"
else
check: check-python check-cover_check
	@echo
	@echo "All self-tests passed."
endif

# The claim this project rests on, checked end to end on a graph small enough to
# finish in seconds: build a cover from the fixture, prove it spells exactly
# the windows the haplotypes spell, then scan it and place the hits.
smoke: $(SMOKE_CHECKER)
	rm -rf $(SMOKE_DIR) && mkdir -p $(SMOKE_DIR)
	VG=$(VGBIN) scripts/make_cover.sh --gbz $(CURDIR)/$(FIXTURE) \
	    --out-prefix $(SMOKE_DIR)/ebv
ifeq ($(SMOKE_CHECKER),)
	@echo "== skipping cover_check: VG names no built vg source checkout, so the"
	@echo "   checker cannot be linked. The rest of the route still runs. Set"
	@echo "   VG=~/dev/vg to also prove the cover holds every window the"
	@echo "   haplotypes hold and nothing else."
else
	@echo "== is the cover exactly the haplotypes' windows?"
	$(CHECKER) -k $(K) $(FIXTURE) $(SMOKE_DIR)/ebv.gref.fa $(SMOKE_DIR)/ebv.tigs.fa
endif
	@echo "== scan the cover with a panel drawn from it"
	$(PY) $(PANOFF)/make_guides.py $(SMOKE_DIR)/ebv.gref.fa -k 20 --seed 1 \
	    -o $(SMOKE_DIR)/guides.txt
	$(PY) $(PANOFF)/scan.py $(SMOKE_DIR)/ebv.gref.fa --guides $(SMOKE_DIR)/guides.txt \
	    --pam NGG --max-mm 4 -o $(SMOKE_DIR)/hits.gref.tsv
	$(PY) $(PANOFF)/scan.py $(SMOKE_DIR)/ebv.tigs.fa --guides $(SMOKE_DIR)/guides.txt \
	    --pam NGG --max-mm 4 -o $(SMOKE_DIR)/hits.tigs.tsv
	@echo "== place the junction-tig hits in reference coordinates"
	printf '#guide\twindow\n' > $(SMOKE_DIR)/report.tsv
	awk -F'\t' '!/^#/{print $$1"\t"$$5}' $(SMOKE_DIR)/hits.tigs.tsv | sort -u \
	    >> $(SMOKE_DIR)/report.tsv
	$(PY) $(PANOFF)/gref_report.py --report $(SMOKE_DIR)/report.tsv \
	    --gref-hits $(SMOKE_DIR)/hits.gref.tsv --segs $(FIXTURE_SEGS) \
	    --tigs-gaf $(SMOKE_DIR)/ebv.tigs.gaf \
	    --tigs-hits $(SMOKE_DIR)/hits.tigs.tsv \
	    -o $(SMOKE_DIR)/placed.tsv
	@echo "== check every exact coordinate against the graph's own haplotypes"
	$(VGBIN) paths -x $(FIXTURE) -F -H > $(SMOKE_DIR)/haps.fa
	$(PY) $(PANOFF)/verify_gref_coords.py $(SMOKE_DIR)/placed.tsv $(SMOKE_DIR)/haps.fa
	@echo
	@echo "Smoke test passed. Its files are in $(SMOKE_DIR)/."

clean:
	$(MAKE) -C tools/cover_check clean
	rm -rf $(SMOKE_DIR)
