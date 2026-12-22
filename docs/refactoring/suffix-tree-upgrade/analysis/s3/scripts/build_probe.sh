#!/usr/bin/env bash
# ST-S3 work package S3-0: builds the measurement program of analysis/s3 (the commands ms-self, ms, forms, reads, smem, docs, batch, strand, corpus).
#
# What it does: takes the sources of src/SuffixTree/Algorithms of the CURRENT HEAD with `git archive` into <work>/src (so that the repository's tree is never built or changed), copies
# the overlay sources (analysis/s3/overlay/*.cs) into the copy of SuffixTree.Esa (they read its internal types) and the console project (analysis/s3/probe) next to it, and publishes
# the program in Release with the repository's own build properties (analyzers on for SuffixTree.Esa) into <work>/bin. The head that was built is written to <work>/bin/HEAD.txt.
#
# Rerun:   scripts/build_probe.sh <work directory>      # e.g. a directory under the bench directory; then:  dotnet <work>/bin/S3Probe.dll <command> [--key value ...]
set -euo pipefail
WORK=${1:?usage: build_probe.sh <work directory>}
HERE=$(cd "$(dirname "$0")/.." && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
REV=$(git -C "$REPO" rev-parse HEAD)
rm -rf "$WORK/src" "$WORK/bin"
mkdir -p "$WORK/src" "$WORK/bin"
git -C "$REPO" archive "$REV" .editorconfig Directory.Build.props Directory.Packages.props src/SuffixTree/Algorithms src/SuffixTree/Directory.Build.props | tar -x -C "$WORK/src"
ESA="$WORK/src/src/SuffixTree/Algorithms/SuffixTree.Esa"
mkdir -p "$ESA/S3Probe" "$WORK/src/src/SuffixTree/S3ProbeApp"
cp "$HERE"/overlay/*.cs "$ESA/S3Probe/"
cp "$HERE/probe/S3Probe.csproj" "$HERE/probe/Program.cs" "$WORK/src/src/SuffixTree/S3ProbeApp/"
( cd "$WORK/src/src/SuffixTree/S3ProbeApp" && dotnet publish S3Probe.csproj -c Release -o "$WORK/bin" -v q --nologo )
echo "$REV" > "$WORK/bin/HEAD.txt"
echo "built the head $REV into $WORK/bin"
