# TEMPORARY hand-off image R15-14j-accession-scans: BLAST+ 2.12.0 (the reference program of the accession table) + python3. Exhaustive scans of the numbers of the accession prefixes (see README.md).
# Build and run with `--platform linux/amd64` (Apple Silicon: emulated, slower). No account data, no secrets; the download uses the neutral User-Agent "Seqeron-review/1.0".
ARG BASE=debian:12-slim
FROM --platform=linux/amd64 ${BASE}
RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends ca-certificates curl python3 zip procps \
 && rm -rf /var/lib/apt/lists/*
# BLAST+ 2.12.0 from the NCBI FTP site: the archive is checked against the .md5 file that sits next to it; the build FAILS (fail fast) when they differ or blastp does not report 2.12.0
ARG BLAST_URL=https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.12.0/ncbi-blast-2.12.0+-x64-linux.tar.gz
RUN set -e; cd /opt \
 && curl -fsSL -A "Seqeron-review/1.0" -o blast.tgz "$BLAST_URL" \
 && curl -fsSL -A "Seqeron-review/1.0" -o blast.tgz.md5 "$BLAST_URL.md5" \
 && echo "$(cut -d' ' -f1 blast.tgz.md5)  blast.tgz" | md5sum -c - \
 && tar xzf blast.tgz && rm blast.tgz \
 && ln -s /opt/ncbi-blast-2.12.0+/bin/blastp /usr/local/bin/blastp \
 && blastp -version | tee /opt/blast-version.txt && grep -q "2.12.0+" /opt/blast-version.txt
WORKDIR /work
