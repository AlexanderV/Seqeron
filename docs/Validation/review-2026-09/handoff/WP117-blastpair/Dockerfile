# TEMPORARY hand-off image WP117-blastpair: `mafft --blastpair` of MAFFT 7.505-1 (Debian 12 "bookworm") with the programs it was written for: blastall / formatdb of the NCBI C toolkit (BLAST 2.2.26, the Debian 8
# package "blast2" from archive.debian.org) and fasta34 (FASTA 34.26.5, built from the archive kept in handoff/A2-19c-fastaparttree). The audit sandbox has BLAST+ only, whose XML and database builder differ.
# Built and run with --platform linux/amd64 (Apple Silicon: emulated). No account data, no secrets.
FROM --platform=linux/amd64 debian:jessie AS blast
RUN printf 'deb http://archive.debian.org/debian jessie main\n' > /etc/apt/sources.list \
 && apt-get -o Acquire::Check-Valid-Until=false update \
 && DEBIAN_FRONTEND=noninteractive apt-get -o Acquire::Check-Valid-Until=false install -y --force-yes --no-install-recommends blast2 \
 && mkdir -p /opt/blast/bin /opt/blast/lib \
 && cp /usr/bin/blastall /usr/bin/formatdb /opt/blast/bin/ \
 && ldd /opt/blast/bin/blastall /opt/blast/bin/formatdb | awk '/=> \//{print $3}' | sort -u | grep -Ev '/(libc|libm|libpthread|libdl|librt)[.-]' | xargs -I{} cp -L {} /opt/blast/lib/ \
 && ls -l /opt/blast/bin /opt/blast/lib

FROM --platform=linux/amd64 debian:12-slim
RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends ca-certificates gcc libc6-dev make python3 gzip mafft ncbi-data \
 && rm -rf /var/lib/apt/lists/* \
 && mafft --version 2>&1 | head -1
COPY --from=blast /opt/blast /opt/blast
COPY context/fetch_fasta34.py /opt/fetch_fasta34.py
COPY context/inputs /opt/inputs
RUN mkdir -p /opt/fasta34src && cd /opt/fasta34src && python3 -I /opt/fetch_fasta34.py /opt/inputs > /opt/fasta34.build.log 2>&1 && command -v fasta34
COPY context/generate_mafft_wp117_oracle.py context/mafft_command_oracle_lib.py /opt/oracle/
COPY context/record.py /opt/oracle/record.py
# pre-flight at build time: every program answers before any case is run
RUN printf '>a\nACDEFGHIKLMNPQRSTVWY\n>b\nACDEFGHIKLMPQRSTVWY\n>c\nACDEFGHKLMNPQRSTVW\n' > /tmp/p.fa && cd /tmp && LD_LIBRARY_PATH=/opt/blast/lib NCBI=/etc/ncbi /opt/blast/bin/formatdb -i p.fa -o F \
 && LD_LIBRARY_PATH=/opt/blast/lib NCBI=/etc/ncbi /opt/blast/bin/blastall -p blastp -d p.fa -i p.fa -m 7 | grep -q '          <Hit_def>' && rm -f /tmp/p.*
WORKDIR /work
