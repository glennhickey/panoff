# An image with panoff and everything it needs: a vg that has `vg unitigs`,
# the cover_check binary built against it, and Cas-OFFinder on a CPU OpenCL
# device so that the second engine can actually be run.
#
#   docker build -t panoff .                     # ~30 min, almost all of it vg
#   docker run --rm panoff make check VG=/opt/vg
#   docker run --rm panoff make smoke VG=/opt/vg SMOKE_DIR=/tmp/smoke
#   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" -w /data panoff \
#       make_cover.sh --gbz yours.gbz
#
# --user is required whenever a mounted directory is written to. The image
# runs as uid 1001 and your files are yours, so without it every tool that
# writes its output fails on the mount.
#
# `make smoke` needs SMOKE_DIR somewhere writable, because the install belongs
# to root and the image runs as an unprivileged user.
#
# vg is pinned to a release tag rather than built from "the latest vg", which
# is a moving target. Bump VG_TAG to move it, and re-run `make smoke` against
# the new vg before trusting it: the tig placement gref_report.py reads is vg's
# output format, and it has changed twice -- once in where gref places a tig,
# and again in v1.79.0, which dropped the placement CIGAR from the tig FASTA
# description. The GAF's gr:Z tag carried it all along, and still does.
#
# MAKE_JOBS caps vg's build parallelism. The default uses every core, which
# is what a build host wants and what a shared login node does not.
#
# Three build stages, because vg's build tree is several GB and Cas-OFFinder
# needs a compiler and OpenCL headers that the finished image does not.

# 24.04 for its g++ 13: vg wants GCC 10 or newer with C++20, and this is the
# compiler the pinned commit is known to build with.
ARG UBUNTU=ubuntu:24.04

# ---------------------------------------------------------------- vg + checker
FROM ${UBUNTU} AS vg

# vg's build dependencies, taken verbatim from the DEPS block of vg's own
# Dockerfile rather than guessed. Dropping one does not fail the apt step, it
# fails forty minutes into the compile, so the list is kept whole.
#
# libjitterentropy3-dev is installed separately and only if it exists. It is
# there to satisfy a dependency libssl-dev should declare itself, and the
# package is absent on Ubuntu 24.04, where libssl-dev no longer needs it.
# vg's own Makefile filters it out the same way.
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y \
        make git build-essential protobuf-compiler libprotoc-dev libjansson-dev libbz2-dev \
        libncurses5-dev automake gettext autopoint libtool jq bsdmainutils bc rs parallel npm \
        samtools curl unzip redland-utils librdf-dev cmake pkg-config wget gtk-doc-tools \
        raptor2-utils rasqal-utils bison flex gawk libgoogle-perftools-dev liblz4-dev liblzma-dev \
        libffi-dev libfontconfig-dev libfreetype-dev libglib2.0-dev libpcre2-dev libpng-dev \
        libprotobuf-dev libboost-all-dev tabix bcftools libzstd-dev pybind11-dev \
        python3-pybind11 pandoc libssl-dev kmc meson \
    && if apt-cache show libjitterentropy3-dev > /dev/null 2>&1; then \
           DEBIAN_FRONTEND=noninteractive apt-get install -y libjitterentropy3-dev; \
       fi \
    && rm -rf /var/lib/apt/lists/*

# `vg unitigs` and `vg paths --gref-segs` both come from here. A tag names one
# commit for good, so a later push to vg cannot change what this image contains.
# v1.79.0 is the first release that has `vg unitigs`.
ARG VG_REPO=https://github.com/vgteam/vg.git
ARG VG_TAG=v1.79.0
ARG MAKE_JOBS=
#
# LD_LIBRARY_PATH, and not just the RUNPATH the link already bakes in. vg
# builds its own Cairo and pixman into lib/ and points bin/vg's RUNPATH there,
# but a RUNPATH is not inherited by a library loaded on behalf of another one:
# the loader finds libcairo.so.2 for vg and then looks for libcairo's own
# libpixman-1.so.0 without consulting vg's RUNPATH. On a machine with a system
# pixman that goes unnoticed, and in an image without one vg does not start.
#
# The shared libraries are collected into a directory of their own, because the
# runtime stage wants those 30 MB and not the static archives beside them.
RUN git clone --branch "${VG_TAG}" "${VG_REPO}" /opt/vg \
    && cd /opt/vg \
    && git submodule update --init --recursive \
    && make -j"${MAKE_JOBS:-$(nproc)}" \
    && mkdir -p /opt/vgdist/lib \
    && cp -a lib/*.so* /opt/vgdist/lib/ \
    && LD_LIBRARY_PATH=/opt/vg/lib ./bin/vg version \
    && LD_LIBRARY_PATH=/opt/vg/lib ./bin/vg help 2>&1 | grep -q -- '-- unitigs'
ENV LD_LIBRARY_PATH=/opt/vg/lib

# cover_check links vg's static libraries, so it is built here, where they are.
COPY tools/cover_check /opt/panoff/tools/cover_check
RUN make -C /opt/panoff/tools/cover_check VG=/opt/vg

# ------------------------------------------------------------- Cas-OFFinder
# Built from source at a pinned tag against pocl, which gives an OpenCL CPU
# device. Without one, Cas-OFFinder has no device to run on: this image has no
# GPU driver, so panoff's `--device C` is the only thing that works here.
FROM ${UBUNTU} AS casoffinder
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates \
        opencl-headers ocl-icd-opencl-dev libpocl-dev \
    && rm -rf /var/lib/apt/lists/*
ARG CASOFF_REPO=https://github.com/snugel/cas-offinder.git
ARG CASOFF_TAG=2.4.1
RUN git clone --branch "${CASOFF_TAG}" --depth 1 "${CASOFF_REPO}" /src/cas-offinder \
    && cmake -S /src/cas-offinder -B /src/build -DCMAKE_BUILD_TYPE=Release \
    && cmake --build /src/build -j"$(nproc)" \
    && find /src/build -name 'cas-offinder*' -type f -perm -u+x -exec cp {} /usr/local/bin/cas-offinder \;

# ------------------------------------------------------------------- runtime
FROM ${UBUNTU} AS runtime
LABEL org.opencontainers.image.title="panoff" \
      org.opencontainers.image.description="CRISPR off-target search against a pangenome graph, by linear reduction"

# pocl-opencl-icd registers the CPU device that Cas-OFFinder needs at run time.
# The rest are what vg and cover_check were linked against.
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        python3 python3-numpy \
        make bash gawk coreutils gzip \
        libgomp1 libzstd1 zlib1g libssl3 \
        libjansson4 libncurses6 libtcmalloc-minimal4 libcairo2 \
        pocl-opencl-icd ocl-icd-libopencl1 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=vg /opt/vg/bin/vg /opt/vg/bin/vg
# vg's bundled Cairo and pixman, which it loads at run time. cover_check needs
# nothing here, having linked vg's static archives instead.
COPY --from=vg /opt/vgdist/lib/ /opt/vg/lib/
COPY --from=vg /opt/panoff/tools/cover_check/cover_check /opt/panoff/tools/cover_check/cover_check
COPY --from=casoffinder /usr/local/bin/cas-offinder /usr/local/bin/cas-offinder

# The scripts, the fixtures and the build rules. Not reproduce/, whose cluster
# drivers nothing in the image runs.
COPY Makefile README.md LICENSE /opt/panoff/
COPY scripts /opt/panoff/scripts
COPY src /opt/panoff/src
COPY tests /opt/panoff/tests
COPY tools/cover_check/Makefile tools/cover_check/cover_check.cpp /opt/panoff/tools/cover_check/
COPY tools/cover_check/test /opt/panoff/tools/cover_check/test

ENV LD_LIBRARY_PATH=/opt/vg/lib \
    PATH=/opt/vg/bin:/opt/panoff/scripts:/opt/panoff/tools/cover_check:$PATH \
    VG=/opt/vg \
    PYTHONDONTWRITEBYTECODE=1
WORKDIR /opt/panoff

# A non-root user, and nothing in the image is writable by it. panoff's tools
# put their scratch under TMPDIR rather than beside themselves, so this works.
RUN useradd --create-home --shell /bin/bash panoff
USER panoff

# Fail the build rather than ship an image whose tools do not run. This also
# proves the read-only-install path, since /opt/panoff belongs to root.
RUN scripts/check_env.sh && make check VG=/opt/vg

CMD ["bash"]
