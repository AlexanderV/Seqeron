#!/usr/bin/env bash
# One command: builds the image (BLAST+ 2.12.0), runs the network-free pre-flight (`docker run --network none`; the build is stopped when it fails), then the scans of inputs/jobs.tsv, and zips ./out into ./returned/.
# Apple Silicon: the image is linux/amd64 (emulated; slow: use the shards).   Settings (this package's names only):
#   ACCSCAN_PREFLIGHT_ONLY=1 ./run.sh                  the check of the package (about 2 minutes plus the build)
#   ACCSCAN_GROUPS=A,B ./run.sh                        the small groups first (A: 15 jobs, B: 633 jobs of 10^6 numbers)
#   ACCSCAN_SHARD=0/4 ./run.sh   (and 1/4, 2/4, 3/4 in other folders / machines)   share the job list
#   ACCSCAN_MAX_HOURS=8 ./run.sh                       stop after the job that is running at 8 hours; run again to continue (finished pairs are kept in out/state)
set -uo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-r1514j-accscan:blast2.12.0
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
SRC=../../../../../scripts/alignment/generate_blast_accession_table.py
[ -f "$SRC" ] || { echo "the repository script $SRC is missing (run from a full checkout)" >&2; exit 1; }
mkdir -p lib out returned
cp "$SRC" lib/generate_blast_accession_table.py
pack() {   # the next session reads whatever is in the zip (state files are written pair by pair)
  rm -f returned/R15-14j-accession-scans-out.zip returned/R15-14j-accession-scans-out.tar.gz
  if command -v zip > /dev/null; then zip -qr returned/R15-14j-accession-scans-out.zip out; else tar czf returned/R15-14j-accession-scans-out.tar.gz out; fi
  ls -l returned
  echo "Send back: docs/Validation/review-2026-09/handoff/R15-14j-accession-scans/returned/ (the archive above)."
}
trap pack EXIT
docker build --platform linux/amd64 -t "$IMAGE" . 2>&1 | tee out/build.log
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "the image did not build (see out/build.log): stop" >&2; exit 3; }
# 1. the network-free pre-flight: the program, the disk, the self-test ranges; nothing else starts when it fails
docker run --rm --network none --platform linux/amd64 -v "$PWD":/work -e ACCSCAN_PREFLIGHT_ONLY=1 "$IMAGE" /work/in_container.sh 2>&1 | tee out/preflight_console.log
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "PRE-FLIGHT FAILED: nothing was scanned (see out/preflight.log)" >&2; exit 2; }
[ "${ACCSCAN_PREFLIGHT_ONLY:-0}" = 1 ] && exit 0
# 2. the scans (the settings of this package are passed by name, nothing else of this shell)
docker run --rm --network none --platform linux/amd64 -v "$PWD":/work -e ACCSCAN_UID="$(id -u)" -e ACCSCAN_GID="$(id -g)" \
  -e ACCSCAN_GROUPS="${ACCSCAN_GROUPS:-}" -e ACCSCAN_SHARD="${ACCSCAN_SHARD:-}" -e ACCSCAN_MAX_HOURS="${ACCSCAN_MAX_HOURS:-}" -e ACCSCAN_LIMIT="${ACCSCAN_LIMIT:-}" "$IMAGE" /work/in_container.sh 2>&1 | tee -a out/run_console.log
