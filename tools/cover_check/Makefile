# Build cover_check against a built vg checkout, and test it:
#
#   make VG=/path/to/vg
#   make check VG=/path/to/vg
#
# VG names the checkout whose include/ and lib/ hold the GBWTGraph, GBWT,
# libhandlegraph and SDSL headers and libraries. We link those libraries
# statically, so the binary runs without LD_LIBRARY_PATH and keeps working
# when the checkout is rebuilt or moved. The test also runs $(VG)/bin/vg, to
# turn test/tiny.gfa into a GBZ.

CXX ?= g++
CXXFLAGS ?= -O2 -g -Wall -Wextra
VG_LIBS = gbwtgraph gbwt handlegraph sdsl divsufsort divsufsort64
VG_ARCHIVES = $(foreach lib,$(VG_LIBS),$(VG)/lib/lib$(lib).a)

ifeq ($(VG),)
ifneq ($(MAKECMDGOALS),clean)
$(error Set VG to a built vg checkout, as in: make VG=$$HOME/dev/vg)
endif
endif

cover_check: cover_check.cpp $(VG_ARCHIVES)
	$(CXX) $(CXXFLAGS) -std=c++17 -fopenmp -isystem $(VG)/include $< -o $@ \
	    $(VG_ARCHIVES) -lz -lzstd -lcrypto -lpthread

check: cover_check
	test/run_tests.sh ./cover_check $(VG)/bin/vg

# Test the binary as it stands, with no vg checkout to rebuild it from. That is
# what a container image holds: this binary and a vg to run, but not the static
# archives the link needed. VG still has to name a vg, which the test runs to
# turn test/tiny.gfa into a GBZ.
check-only:
	test/run_tests.sh ./cover_check $(VG)/bin/vg

clean:
	rm -f cover_check

.PHONY: check check-only clean
