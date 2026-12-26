#!/usr/bin/env bash
# Rebuilds the UCSC cpg_lh oracle (B15 R3-H3): downloads the public kent sources, compiles them, runs the binary on
# TestData/CpGIslands/sequences.tsv (as FASTA) and prints the raw program output. Usage: cpg_lh_oracle.sh [workdir]
set -euo pipefail
W=${1:-$(mktemp -d)}; R=$(cd "$(dirname "$0")/../../../.." && pwd)
mkdir -p "$W"; cd "$W"
for f in cpg_lh.c readseq.c readseq.h; do
  curl -sSf -A Seqeron-review/1.0 -O "https://raw.githubusercontent.com/ucscGenomeBrowser/kent/master/src/utils/cpgIslandExt/$f"
done
gcc -O1 -o cpg_lh cpg_lh.c readseq.c -lm
grep -v '^#' "$R/tests/Seqeron/Seqeron.Genomics.Tests/TestData/CpGIslands/sequences.tsv" | awk -F'\t' '{print ">"$1"\n"$2}' > seqs.fa
./cpg_lh seqs.fa
