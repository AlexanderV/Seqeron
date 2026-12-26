#!/usr/bin/env bash
# One command: build the image (compiles ClustalW 2.1 from the Debian source), run the 1 800 + 2 100 sets of inputs/cases.jsonl.gz and inputs/cases_align.jsonl.gz, zip ./out into ./returned/. Apple Silicon: the image is linux/amd64 (emulated).
set -euo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-clustalw-upgma-tree:2.1
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
python3 selftest.py   # network-free: the harness against a mock program (a few seconds)
docker build --platform linux/amd64 -t "$IMAGE" .
rm -rf out; mkdir -p out returned
docker run --rm --platform linux/amd64 -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -v "$PWD":/work "$IMAGE" bash /work/in_container.sh 2>&1 | tee out/run_console.log
rm -f returned/A2-14f-clustalw-upgma-tree-out.zip returned/A2-14f-clustalw-upgma-tree-out.tar.gz
if command -v zip > /dev/null; then zip -qr returned/A2-14f-clustalw-upgma-tree-out.zip out; else tar czf returned/A2-14f-clustalw-upgma-tree-out.tar.gz out; fi
ls -l returned
echo "Send back: docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree/returned/ (the archive above)."
