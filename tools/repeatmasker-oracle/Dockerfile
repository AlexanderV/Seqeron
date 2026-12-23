# syntax=docker/dockerfile:1
# RepeatMasker oracle image for Seqeron (ANNOT-REPEATLIB-001, B11 F73).
#
# Everything licensed is downloaded from the upstream release URLs at BUILD time; nothing is stored in the repository.
# For the builder's own use only - do NOT redistribute the built image (RepeatMasker OSL-2.1, TRF AGPL-3.0, see README.md).
#
# Targets
#   repeatmasker (default) : RepeatMasker + RMBlast + TRF + HMMER, no .NET
#   compare                : repeatmasker + .NET 10 SDK, so compare.py can also run Seqeron's RepeatLibraryAnnotator
FROM ubuntu:24.04 AS repeatmasker

ARG RM_VERSION=4.1.9
ARG RMBLAST_VERSION=2.17.1
ARG TRF_VERSION=4.09.1
ENV DEBIAN_FRONTEND=noninteractive LANG=C.UTF-8

# perl >= 5.8 + modules RepeatMasker uses (Text::Soundex is the only one not in perl-base/perl-modules),
# python3-h5py for famdb.py, hmmer (RepeatMasker configure asks for it), build-essential only for TRF.
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl build-essential autoconf automake \
      perl libtext-soundex-perl libjson-perl liburi-perl libwww-perl hmmer python3 python3-h5py \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /opt

# TRF (Tandem Repeats Finder, AGPL-3.0): built from the upstream source tag.
RUN curl -fsSL -A "Seqeron-review/1.0" "https://github.com/Benson-Genomics-Lab/TRF/archive/refs/tags/v${TRF_VERSION}.tar.gz" -o trf.tgz \
 && tar xzf trf.tgz && cd "TRF-${TRF_VERSION}" && ./configure && make -j"$(nproc)" \
 && install -m 0755 src/trf /usr/local/bin/trf && cd /opt && rm -rf trf.tgz "TRF-${TRF_VERSION}"

# RMBlast (NCBI BLAST+ with the RepeatMasker patch; public domain / NCBI), prebuilt x64-linux binaries.
RUN curl -fsSL -A "Seqeron-review/1.0" "https://www.repeatmasker.org/rmblast/rmblast-${RMBLAST_VERSION}+-x64-linux.tar.gz" -o rmblast.tgz \
 && tar xzf rmblast.tgz && rm rmblast.tgz && ln -s "/opt/rmblast-${RMBLAST_VERSION}" /opt/rmblast

# RepeatMasker (OSL-2.1). The tarball ships the Dfam root FamDB partition (dfam39_full.0.h5, ~77 MB); with -lib it is not used for the search.
# Further FamDB partitions (needed for `RepeatMasker -species <taxon below Amniota>`, 4-11 GB packed and up to 50+ GB unpacked each) are NEVER baked into
# the image: `run.sh fetch-dfam <partition|taxon> <cache-dir>` downloads them on demand and run.sh mounts <cache-dir> read-write over
# /opt/RepeatMasker/Libraries/famdb (the directory RepeatMasker reads; verified with -species Metazoa, F75). rmlib.config there is only read by `configure`.
RUN curl -fsSL -A "Seqeron-review/1.0" "https://www.repeatmasker.org/RepeatMasker/RepeatMasker-${RM_VERSION}.tar.gz" -o rm.tgz \
 && tar xzf rm.tgz && rm rm.tgz \
 && cd /opt/RepeatMasker \
 && printf '\n' | perl ./configure -trf_prgm /usr/local/bin/trf -rmblast_dir /opt/rmblast/bin -hmmer_dir /usr/bin -default_search_engine rmblast \
 && ln -s /opt/RepeatMasker/RepeatMasker /usr/local/bin/RepeatMasker

# Fail the build early if the install is broken.
RUN RepeatMasker -v

WORKDIR /work
ENTRYPOINT ["RepeatMasker"]

# ------------------------------------------------------------------------------------------------------------------
FROM repeatmasker AS compare
# .NET 10 SDK copied from Microsoft's official image (MIT); only needed to build/run the Seqeron driver.
COPY --from=mcr.microsoft.com/dotnet/sdk:10.0 /usr/share/dotnet /usr/share/dotnet
RUN ln -s /usr/share/dotnet/dotnet /usr/local/bin/dotnet \
 && apt-get update && apt-get install -y --no-install-recommends python3 libicu74 libssl3 \
 && rm -rf /var/lib/apt/lists/*
ENV DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_ROOT=/usr/share/dotnet
ENTRYPOINT ["python3", "/repo/tools/repeatmasker-oracle/compare.py"]
