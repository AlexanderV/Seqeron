# syntax=docker/dockerfile:1
# B10 binaries hand-off image: builds the REAL reference tools (Musket 1.1, TRF 4.10, MUMmer 4 incl. mgaps/nucmer,
# Bowtie 2, miniprot, cutadapt) plus apt/pip tools for future work packages (hmmer, velvet, idba, spades, jellyfish, quast), and runs
# deterministic parity inputs through them. STATUS (R16-WP1): hmmer, velvet, idba, spades,
# jellyfish, bowtie2, mummer 3.23, trf 4.09.1, cutadapt are apt packages that the review runs directly; this image is still the only way to
# build the container-only tools (Musket, Quake, TRF 4.10, miniprot, BESST, quast): the review sandbox refuses to build downloaded
# third-party code, so the first run of those steps is the owner's.
#
# Build (repository root = build context):
#   docker build -f tools/review/b10-binaries-handoff/Dockerfile -t seqeron-b10-binaries .
# Run (no network needed; results go to the mounted folder):
#   docker run --rm --network none -v "$PWD/b10-return:/out" seqeron-b10-binaries
# or use run-docker.sh next to this file. `container-run.sh --selftest` (host, python3 + dotnet only) checks the package without the binaries. The build DOWNLOADS the sources (sourceforge, github, apt mirrors); nothing is
# uploaded; no credentials, no build arguments that could carry one.
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential git ca-certificates curl python3 zlib1g-dev autoconf automake libtool pkg-config \
      bowtie2 samtools file python3-pip perl wget \
 && rm -rf /var/lib/apt/lists/*

ARG MUSKET_URL=https://sourceforge.net/projects/musket/files/musket-1.1.tar.gz/download
ARG TRF_REF=v4.10.0
ARG MUMMER_URL=https://github.com/mummer4/mummer/releases/download/v4.0.1/mummer-4.0.1.tar.gz
ARG MINIPROT_REF=v0.13

WORKDIR /opt/src
# every build step appends the exact source identity (sha256 / commit) to VERSIONS.txt so the return archive is self-describing
RUN mkdir -p /opt/handoff && : > /opt/handoff/VERSIONS.txt

# SourceForge answers a bare curl with an HTML interstitial: browser-like User-Agent, redirects followed, retries, and a `file` check that the
# download really is a gzip tarball before it is unpacked (a failure here stops the build with a readable message instead of a tar error).
ARG BROWSER_UA="Mozilla/5.0 (X11; Linux x86_64; rv:128.0) Gecko/20100101 Firefox/128.0"
RUN set -e; curl -fsSL --retry 3 -A "$BROWSER_UA" -o musket.tgz "$MUSKET_URL" \
 && { file musket.tgz | tee -a /opt/handoff/VERSIONS.txt | grep -q "gzip compressed" || { echo "musket.tgz is not a gzip tarball (SourceForge interstitial?): $(head -c 300 musket.tgz)"; exit 1; }; } \
 && sha256sum musket.tgz >> /opt/handoff/VERSIONS.txt \
 && mkdir musket && tar xzf musket.tgz -C musket --strip-components=1 && cd musket && make CXXFLAGS="-O3 -fopenmp -include cstdint -include cstring" \
 && install -m 0755 musket /usr/local/bin/musket

RUN set -e; git clone https://github.com/Benson-Genomics-Lab/TRF.git && cd TRF && git checkout "$TRF_REF" \
 && echo "TRF $TRF_REF $(git rev-parse HEAD)" >> /opt/handoff/VERSIONS.txt \
 && if [ ! -x configure ]; then autoreconf -fi; fi \
 && mkdir build && cd build && ../configure && make -j4 \
 && install -m 0755 src/trf /usr/local/bin/trf

RUN set -e; curl -fsSL --retry 3 -A "$BROWSER_UA" -o mummer.tgz "$MUMMER_URL" && file mummer.tgz | grep -q "gzip compressed" && sha256sum mummer.tgz >> /opt/handoff/VERSIONS.txt \
 && mkdir mummer && tar xzf mummer.tgz -C mummer --strip-components=1 && cd mummer \
 && ./configure --prefix=/opt/mummer && make -j4 && make install \
 && ls /opt/mummer/libexec/mummer/mgaps \
 && PATH=/opt/mummer/bin:$PATH sh -c 'command -v nucmer delta-filter dnadiff show-coords show-snps show-diff'

RUN set -e; git clone https://github.com/lh3/miniprot.git && cd miniprot && git checkout "$MINIPROT_REF" \
 && echo "miniprot $MINIPROT_REF $(git rev-parse HEAD)" >> /opt/handoff/VERSIONS.txt \
 && make && install -m 0755 miniprot /usr/local/bin/miniprot

RUN pip3 install --break-system-packages cutadapt==5.2 && echo "cutadapt $(cutadapt --version)" >> /opt/handoff/VERSIONS.txt
RUN { echo "bowtie2 $(bowtie2 --version | head -1)"; echo "samtools $(samtools --version | head -1)"; } >> /opt/handoff/VERSIONS.txt

# Optional tools for FUTURE work packages (inputs generated and outputs stored by container-run.sh; no C# comparator yet). Every install is
# independent and non-fatal: a missing package only turns its step into FAIL in STATUS.tsv. Versions are recorded in VERSIONS.txt.
RUN for p in hmmer velvet idba spades jellyfish; do \
      if apt-get update -qq && apt-get install -y --no-install-recommends $p; then echo "apt $p $(dpkg-query -W -f='${Version}' $p)" >> /opt/handoff/VERSIONS.txt; \
      else echo "apt $p INSTALL FAILED" >> /opt/handoff/VERSIONS.txt; fi; done; rm -rf /var/lib/apt/lists/*
RUN { pip3 install --break-system-packages quast && echo "quast $(pip3 show quast | sed -n 2p)" >> /opt/handoff/VERSIONS.txt; } \
 || echo "pip quast INSTALL FAILED" >> /opt/handoff/VERSIONS.txt

COPY tools/review/oracles/B10 /opt/handoff/oracles
COPY tools/review/b10-binaries-handoff/gen_inputs.py tools/review/b10-binaries-handoff/container-run.sh /opt/handoff/
RUN chmod +x /opt/handoff/container-run.sh
ENV PATH=/opt/mummer/bin:/opt/mummer/libexec/mummer:$PATH
WORKDIR /opt/handoff
ENTRYPOINT ["/opt/handoff/container-run.sh"]
