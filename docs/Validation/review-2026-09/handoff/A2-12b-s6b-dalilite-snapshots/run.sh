#!/usr/bin/env bash
# One command: build the small image, run 5 (default; `./run.sh run4` repeats run 4) = read the 7 captured PDFs with pdftotext (run5_pdfs.tsv) and probe the hosts that the pages of runs 3 / 4 link to but nobody asked (run5_bases.tsv: CDX + 910 name probes; about 45 - 60 minutes,
# progress on the console), zip ./out into ./returned/A2-12b-s6b-out.<mode>.zip (the zip is ALWAYS written, also after a failure or Ctrl-C).
# Nothing that is downloaded is compiled or run; the downloaded archives stay in ./out/found on your disk and are NOT in the zip (third-party licences; do not commit them).
set -uo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-a2-12b:s6b-dalilite-snapshots
MODE="${1:-run5}"
case "$MODE" in run4|run5) ;; *) echo "usage: ./run.sh [run5|run4]" >&2; exit 2;; esac
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
rm -rf out; mkdir -p out returned
pack() {   # also after Ctrl-C (requests.log is flushed request by request; the script writes report.txt on SIGTERM / SIGINT)
  ./pack_out.sh out returned/A2-12b-s6b-out.$MODE.zip
  ls -l returned
  echo "Send back: docs/Validation/review-2026-09/handoff/A2-12b-s6b-dalilite-snapshots/returned/ (the archive above). Do NOT commit out/found/ (third-party archives)."
}
trap pack EXIT
docker build --platform linux/amd64 -t "$IMAGE" . 2>&1 | tee out/docker_build.log
# --init: tini forwards SIGTERM / SIGINT to in_container.sh, which hands them to the script
docker run --rm --init --platform linux/amd64 -e DALI_MODE="$MODE" -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -v "$PWD":/work "$IMAGE" /work/in_container.sh 2>&1 | tee out/run_console.log
