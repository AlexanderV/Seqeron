#!/usr/bin/env bash
# One command: build the small image, run 6 (default; `./run.sh run5` / `./run.sh run4` repeat the earlier runs): reads ALL 888 pages that run 5 left unread (run6_pages.tsv: the 199 pages that can matter first, then 60 unasked links,
# the CDX of the new prefixes + 637 name probes of run6_bases.tsv, then the 689 per-chain result pages; `PART-DONE` lines in the console mark each finished part; Ctrl-C after a part leaves a complete zip for it).
# Run 5 = read the 7 captured PDFs with pdftotext (run5_pdfs.tsv) and probe the hosts that the pages of runs 3 / 4 link to but nobody asked (run5_bases.tsv: CDX + 910 name probes; about 45 - 60 minutes at 2.5 s delay,
# progress on the console), zip ./out into ./returned/A2-12b-s6b-out.<mode>.zip (the zip is ALWAYS written, also after a failure or Ctrl-C).
# Nothing that is downloaded is compiled or run; the downloaded archives stay in ./out/found on your disk and are NOT in the zip (third-party licences; do not commit them).
set -uo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-a2-12b:s6b-dalilite-snapshots
MODE="${1:-run6}"
PARTS="${2:-a,c,b}"        # run 6 only: `./run.sh run6 b` asks for the part(s) still missing after a Ctrl-C (a = interesting pages, c = new prefixes + name probes, b = per-chain pages); the zip is then ...run6-<parts>.zip
ZIPTAG="$MODE"; [ "$MODE" = run6 ] && [ "$PARTS" != "a,c,b" ] && ZIPTAG="run6-${PARTS//,/}"
case "$MODE" in run4|run5|run6) ;; *) echo "usage: ./run.sh [run6 [a,c,b]|run5|run4]" >&2; exit 2;; esac
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
if [ -d out ]; then rm -rf out.prev; mv out out.prev; fi      # the previous run (e.g. part a of run 6 after a Ctrl-C) stays in ./out.prev; do not commit it
mkdir -p out returned
pack() {   # also after Ctrl-C (requests.log is flushed request by request; the script writes report.txt on SIGTERM / SIGINT)
  ./pack_out.sh out returned/A2-12b-s6b-out.$ZIPTAG.zip
  ls -l returned
  echo "Send back: docs/Validation/review-2026-09/handoff/A2-12b-s6b-dalilite-snapshots/returned/ (the archive above). Do NOT commit out/found/ (third-party archives)."
}
trap pack EXIT
docker build --platform linux/amd64 -t "$IMAGE" . 2>&1 | tee out/docker_build.log
# --init: tini forwards SIGTERM / SIGINT to in_container.sh, which hands them to the script
docker run --rm --init --platform linux/amd64 -e DALI_MODE="$MODE" -e DALI_RUN6_PARTS="$PARTS" -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -v "$PWD":/work "$IMAGE" /work/in_container.sh 2>&1 | tee out/run_console.log
