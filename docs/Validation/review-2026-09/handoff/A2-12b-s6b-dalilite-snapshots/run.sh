#!/usr/bin/env bash
# One command: build the small image, run 6 (default; `./run.sh run5` / `./run.sh run4` repeat the earlier runs): reads ALL 888 pages that run 5 left unread (run6_pages.tsv: the 199 pages that can matter first, then 60 unasked links,
# the CDX of the new prefixes + 637 name probes of run6_bases.tsv, then the 689 per-chain result pages; `PART-DONE` lines in the console mark each finished part; Ctrl-C after a part leaves a complete zip for it).
# Run 5 = read the 7 captured PDFs with pdftotext (run5_pdfs.tsv) and probe the hosts that the pages of runs 3 / 4 link to but nobody asked (run5_bases.tsv: CDX + 910 name probes; about 45 - 60 minutes at 2.5 s delay,
# progress on the console), zip ./out into ./returned/A2-12b-s6b-out.<mode>.zip (the zip is ALWAYS written, also after a failure or Ctrl-C).
# Nothing that is downloaded is compiled or run; the downloaded archives stay in ./out/found on your disk and are NOT in the zip (third-party licences; do not commit them).
#
#   ./run.sh run7      (B09 WP95) asks ONLY what run 6 left unanswered or unasked (run7_pages.tsv: the 2 links that curl refused in run 6, in their normalised form, + the 20 or so unasked links of run-6 pages that name the Holm group hosts or a
#        Dali / Holm / FSSP path, then the links of the newly read pages to a fixed point; run7_asked.txt.gz = the URLs that runs 2 - 6 asked): about 20 - 100 requests, 2 - 10 minutes; zip = returned/A2-12b-s6b-out.run7.zip.
#   ./run.sh run6 resume [returned/A2-12b-s6b-out.run6.zip]
#        CONTINUES a run 6 that was stopped (Ctrl-C) or that stopped itself (8 unanswered URLs in a row = network down): the previous ./out (or the given zip) is kept as ./out.prev and copied into the new ./out/prev_run1/ (a
#        second resume adds prev_run2/ ...); every request that has a FINAL answer there (200 pages whose text was saved, 404, BADURL, TOO-LARGE ...) is NOT asked again, only unanswered ones (GIVEUP / UNRESOLVED / 000 / 5xx /
#        never reached) are; the zip ./returned/A2-12b-s6b-out.run6-resume.zip holds BOTH parts (out/prev_run*/ = the earlier run(s), out/ = this one) and out/RESUME.txt says so.
set -uo pipefail
cd "$(dirname "$0")"
IMAGE=seqeron-a2-12b:s6b-dalilite-snapshots
MODE="${1:-run6}"
PARTS="${2:-a,c,b}"        # run 6 only: `./run.sh run6 b` asks for the part(s) still missing after a Ctrl-C (a = interesting pages, c = new prefixes + name probes, b = per-chain pages); the zip is then ...run6-<parts>.zip
RESUME=0
RESUME_ZIP="${3:-}"
if [ "$MODE" = run6 ] && [ "$PARTS" = resume ]; then RESUME=1; PARTS="a,c,b"; fi
ZIPTAG="$MODE"; [ "$MODE" = run6 ] && [ "$PARTS" != "a,c,b" ] && ZIPTAG="run6-${PARTS//,/}"
if [ "$RESUME" = 1 ]; then
  ZIPTAG=run6-resume; n=1; while [ -e "returned/A2-12b-s6b-out.$ZIPTAG.zip" ]; do n=$((n+1)); ZIPTAG="run6-resume$n"; done
fi
case "$MODE" in run4|run5|run6|run7) ;; *) echo "usage: ./run.sh [run7|run6 [a,c,b|resume [PREVIOUS_ZIP]]|run5|run4]" >&2; exit 2;; esac
command -v docker > /dev/null || { echo "docker not found: install Docker Desktop and start it" >&2; exit 1; }
if [ "$RESUME" = 1 ]; then
  docker info > /dev/null 2>&1 || { echo "the docker daemon is not running: start Docker Desktop first (nothing was changed)" >&2; exit 1; }
  if [ -n "$RESUME_ZIP" ]; then                    # the previous run comes from a returned zip (its entries start with out/)
    [ -f "$RESUME_ZIP" ] || { echo "no such zip: $RESUME_ZIP" >&2; exit 1; }
    rm -rf .resume_tmp && mkdir .resume_tmp && unzip -q "$RESUME_ZIP" -d .resume_tmp || { echo "cannot unzip $RESUME_ZIP" >&2; exit 1; }
    [ -s .resume_tmp/out/requests.log ] || { echo "$RESUME_ZIP has no out/requests.log" >&2; rm -rf .resume_tmp; exit 1; }
    if [ -d out ]; then rm -rf out.aside; mv out out.aside; fi
    rm -rf out.prev; mv .resume_tmp/out out.prev; rm -rf .resume_tmp
  elif [ -s out/requests.log ]; then               # the usual case: the stopped run's ./out
    rm -rf out.prev; mv out out.prev
  elif [ -s out.prev/requests.log ]; then          # a resume that never started (docker failed): ./out.prev is still the previous run
    rm -rf out
  else
    echo "nothing to resume: neither ./out/requests.log nor ./out.prev/requests.log exists (pass a zip: ./run.sh run6 resume returned/A2-12b-s6b-out.run6.zip)" >&2; exit 1
  fi
  mkdir -p out returned
  n=0                                              # earlier parts first (prev_run1 ...), then ./out.prev itself as the newest previous part; found/ (third-party archives) and listings/ are not copied
  for d in $(ls -d out.prev/prev_run* 2>/dev/null | sort -V); do n=$((n+1)); mkdir -p "out/prev_run$n"; cp -a "$d"/. "out/prev_run$n"/; done
  n=$((n+1)); mkdir -p "out/prev_run$n"
  tar -C out.prev --exclude=found --exclude=listings --exclude='prev_run*' --exclude='.tmp*' -cf - . | tar -C "out/prev_run$n" -xf -
  { echo "RESUMED RUN 6 ($(date -u +%FT%TZ)). This zip holds $n previous part(s) and the resumed part:"
    for i in $(seq 1 $n); do echo "  out/prev_run$i/  = part $i (an earlier run: its requests.log / fetch.log / report.txt / pages / cdx)"; done
    echo "  out/             = the resumed part (requests.log / fetch.log / report.txt; its pages are in out/pages)"
    echo "The resumed part did not ask again what the earlier parts had answered finally (RESUMED-SKIP lines); it asked what was unanswered."
    echo "Analyse both with: python3 -I scripts/alignment/analyse_dalilite_snapshots_run4.py --run6 <this zip>"; } > out/RESUME.txt
  echo "RESUME: $n previous part(s) copied into out/prev_run*/ (out.prev stays as a backup; do not commit it)"
else
  if [ -d out ]; then rm -rf out.prev; mv out out.prev; fi      # the previous run (e.g. part a of run 6 after a Ctrl-C) stays in ./out.prev; do not commit it
  mkdir -p out returned
fi
pack() {   # also after Ctrl-C (requests.log is flushed request by request; the script writes report.txt on SIGTERM / SIGINT)
  ./pack_out.sh out returned/A2-12b-s6b-out.$ZIPTAG.zip
  ls -l returned
  echo "Send back: docs/Validation/review-2026-09/handoff/A2-12b-s6b-dalilite-snapshots/returned/ (the archive above). Do NOT commit out/found/ (third-party archives)."
}
trap pack EXIT
docker build --platform linux/amd64 -t "$IMAGE" . 2>&1 | tee out/docker_build.log
# --init: tini forwards SIGTERM / SIGINT to in_container.sh, which hands them to the script
docker run --rm --init --platform linux/amd64 -e DALI_MODE="$MODE" -e DALI_RUN6_PARTS="$PARTS" -e DALI_RESUME="$([ "$RESUME" = 1 ] && echo 1)" -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" -v "$PWD":/work "$IMAGE" /work/in_container.sh 2>&1 | tee out/run_console.log
