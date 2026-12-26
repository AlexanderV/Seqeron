#!/usr/bin/env bash
# One command: self-test, image build (bali_score 3.01 and 4.0 from source, FastSP), 1050 runs on synthetic inputs, ./out zipped into ./returned/.
# Apple Silicon: the image is linux/amd64 (emulated); about 10 - 20 minutes, most of it the image build and the 150 starts of the Java machine.
set -euo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-r15-16-msa-scorers:1
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
docker info > /dev/null 2>&1 || { echo "the Docker daemon does not answer: start Docker Desktop" >&2; exit 1; }
command -v python3 > /dev/null && python3 -B selftest.py
docker build --platform linux/amd64 -t "$IMAGE" .
rm -rf out; mkdir -p out returned
docker run --rm --platform linux/amd64 --network none -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -v "$PWD":/work "$IMAGE" bash /work/in_container.sh 2>&1 | tee out/run_console.log
rm -f returned/R15-16-msa-scorers-out.zip returned/R15-16-msa-scorers-out.tar.gz
if command -v zip > /dev/null; then zip -qr returned/R15-16-msa-scorers-out.zip out; else tar czf returned/R15-16-msa-scorers-out.tar.gz out; fi
ls -l returned
echo "Send back: docs/Validation/review-2026-09/handoff/R15-16-msa-scorers/returned/ (the archive above)."
