#!/bin/bash
# Host-side wrapper: build the image, run it with NO network, collect the return archive. Nothing is sent anywhere.
#   tools/review/b10-binaries-handoff/run-docker.sh [output-folder]        (default ./b10-return)
set -eu
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../../.." && pwd)
OUT=${1:-$PWD/b10-return}; mkdir -p "$OUT"
cd "$ROOT"
docker build -f tools/review/b10-binaries-handoff/Dockerfile -t seqeron-b10-binaries .
docker run --rm --network none -v "$OUT:/out" seqeron-b10-binaries
echo "return archive: $OUT/b10-return.tar.gz"
