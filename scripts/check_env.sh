#!/bin/bash
# Say which of panoff's dependencies are present, and what each one is for.
#
# Usage: check_env.sh
#
# Exits 0 when everything the gref cover route needs is present, 1 otherwise.
# The optional rows never change the exit status. Set VG to name a particular
# vg; otherwise the one on PATH is tested.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
# VG means the built checkout everywhere else in this project, because that is
# what tools/cover_check links against, so a directory is accepted here too
# and the binary inside it used.
VG=${VG:-vg}
[ -d "$VG" ] && VG=$VG/bin/vg
missing=0

# One row of the report. A required check that fails sets the exit status; an
# optional one only tells the reader what they cannot run.
row() {
    local need=$1 ok=$2 what=$3 why=$4
    if [ "$ok" = yes ]; then
        printf '  ok        %-26s %s\n' "$what" "$why"
    elif [ "$need" = required ]; then
        printf '  MISSING   %-26s %s\n' "$what" "$why"
        missing=$((missing + 1))
    else
        printf '  optional  %-26s %s\n' "$what" "$why"
    fi
}

have() { command -v "$1" > /dev/null 2>&1 && echo yes || echo no; }

echo "panoff dependencies:"
row required "$(have python3)" "python3" \
    "every tool in src/panoff is a python3 script"
row required "$(python3 -c 'import numpy' 2>/dev/null && echo yes || echo no)" \
    "numpy" "scan.py, locus.py and make_guides.py need it"
row required "$(have "$VG")" "vg" \
    "builds the cover: make_cover.sh runs \`vg paths -F\` then \`vg unitigs -r\`"

# The two vg features are checked separately, because they arrived in
# different releases: --gref-segs in 1.77.0 and unitigs in 1.79.0. Both helps are captured into variables
# rather than piped: vg prints its help to stderr and exits non-zero, which
# under pipefail would make every such test look like a failure.
gref=no unitigs=no
if [ "$(have "$VG")" = yes ]; then
    paths_help=$("$VG" paths 2>&1 || true)
    case $paths_help in *--gref-segs*) gref=yes ;; esac
    main_help=$("$VG" help 2>&1 || true)
    case $main_help in *"-- unitigs"*) unitigs=yes ;; esac
fi
row required "$gref" "vg paths --gref-segs" \
    "the gref cover, and the segs table with its header (vg >= 1.77.0)"
row required "$unitigs" "vg unitigs" \
    "the junction tigs and their placements (vg >= 1.79.0)"

row optional "$([ -x "$HERE/../tools/cover_check/cover_check" ] && echo yes || echo no)" \
    "tools/cover_check" "proves a cover exact; make -C tools/cover_check VG=..."
row optional "$(have cas-offinder)" "cas-offinder" \
    "a second engine; needs an OpenCL runtime, --device C on a CPU"
row optional "$(have g++)" "g++" \
    "to build cover_check, with OpenMP, zlib, zstd and libcrypto"

if [ "$missing" = 0 ]; then
    echo
    echo "Everything required is present."
    if [ "$unitigs" = yes ]; then
        "$VG" version 2>&1 | head -1 | sed 's/^/  /'
    fi
    exit 0
fi
echo
echo "Missing $missing of the required dependencies. README.md says how to get"
echo "each one, and the container that Dockerfile builds carries all of them."
exit 1
