# syntax=docker/dockerfile:1
# B10 binaries hand-off image: builds the REAL reference tools (Musket 1.1, TRF 4.10, MUMmer 4 incl. mgaps/nucmer,
# Bowtie 2, miniprot) and runs deterministic parity inputs through them. STATUS: written, NOT built and NOT run by
# the review (the review sandbox refuses to build downloaded third-party code). The first run is the owner's.
#
# Build (repository root = build context):
#   docker build -f tools/review/b10-binaries-handoff/Dockerfile -t seqeron-b10-binaries .
# Run (no network needed; results go to the mounted folder):
#   docker run --rm --network none -v "$PWD/b10-return:/out" seqeron-b10-binaries
# or use run-docker.sh next to this file. The build DOWNLOADS the sources (sourceforge, github, apt mirrors); nothing is
# uploaded; no credentials, no build arguments that could carry one.
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential git ca-certificates curl python3 zlib1g-dev autoconf automake libtool pkg-config \
      bowtie2 samtools file python3-pip \
 && rm -rf /var/lib/apt/lists/*

ARG MUSKET_URL=https://sourceforge.net/projects/musket/files/musket-1.1.tar.gz/download
ARG TRF_REF=v4.10.0
ARG MUMMER_URL=https://github.com/mummer4/mummer/releases/download/v4.0.1/mummer-4.0.1.tar.gz
ARG MINIPROT_REF=v0.13

WORKDIR /opt/src
# every build step appends the exact source identity (sha256 / commit) to VERSIONS.txt so the return archive is self-describing
RUN mkdir -p /opt/handoff && : > /opt/handoff/VERSIONS.txt

RUN set -e; curl -fsSL -o musket.tgz "$MUSKET_URL" && sha256sum musket.tgz >> /opt/handoff/VERSIONS.txt \
 && mkdir musket && tar xzf musket.tgz -C musket --strip-components=1 && cd musket && make CXXFLAGS="-O3 -fopenmp -include cstdint -include cstring" \
 && install -m 0755 musket /usr/local/bin/musket

RUN set -e; git clone https://github.com/Benson-Genomics-Lab/TRF.git && cd TRF && git checkout "$TRF_REF" \
 && echo "TRF $TRF_REF $(git rev-parse HEAD)" >> /opt/handoff/VERSIONS.txt \
 && mkdir build && cd build && ../configure && make -j4 \
 && install -m 0755 src/trf /usr/local/bin/trf

RUN set -e; curl -fsSL -o mummer.tgz "$MUMMER_URL" && sha256sum mummer.tgz >> /opt/handoff/VERSIONS.txt \
 && mkdir mummer && tar xzf mummer.tgz -C mummer --strip-components=1 && cd mummer \
 && ./configure --prefix=/opt/mummer && make -j4 && make install \
 && ls /opt/mummer/libexec/mummer/mgaps

RUN set -e; git clone https://github.com/lh3/miniprot.git && cd miniprot && git checkout "$MINIPROT_REF" \
 && echo "miniprot $MINIPROT_REF $(git rev-parse HEAD)" >> /opt/handoff/VERSIONS.txt \
 && make && install -m 0755 miniprot /usr/local/bin/miniprot

RUN pip3 install --break-system-packages cutadapt==5.2 && echo "cutadapt $(cutadapt --version)" >> /opt/handoff/VERSIONS.txt
RUN { echo "bowtie2 $(bowtie2 --version | head -1)"; echo "samtools $(samtools --version | head -1)"; } >> /opt/handoff/VERSIONS.txt

COPY tools/review/oracles/B10 /opt/handoff/oracles
COPY tools/review/b10-binaries-handoff/gen_inputs.py tools/review/b10-binaries-handoff/container-run.sh /opt/handoff/
RUN chmod +x /opt/handoff/container-run.sh
ENV PATH=/opt/mummer/bin:/opt/mummer/libexec/mummer:$PATH
WORKDIR /opt/handoff
ENTRYPOINT ["/opt/handoff/container-run.sh"]
