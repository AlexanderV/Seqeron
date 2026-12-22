#!/usr/bin/env bash
# S2.15b rows P1 / P1c / A1 (PROGRESS-S2.md, "S2.15b pre-registered rows"): one session of the in-process A/B (analysis/bench/abapp, run_s24_ab.sh underneath, the instrument of G5.1 of S2.15).
# For every <label> (a head of common.sh: A = the S1 head, B = that head) the reading of the cell and, beside it, the null (A = B = the S1 head), PROCS processes each (default 15), PASSES 9 blocks, SECS 0.4 s,
# the order of the pair alternating (reading, null / null, reading); the libsais drift control at the start and the end; the build server down and the load below 0.3 before every block of processes.
#   p1_session.sh <tag> <cell> <label>...      cell = <input>:<kind>:<threads> (default of the package: prot_1m:mem:4; P1c: prot_1m:idx:4, dna_10m:mem:1); rows go to
#                                              $RESULTS_DIR/results_s215b_rows_<tag>/<label>/{ab,null}_<input>_<kind>_t<threads>.txt   (a label of a variant: $S/esa_<label> must exist)
#   p1_summarize.py <rows dir>...              the table (label, operation, figure = median over the processes of the per-process median, q25 - q75, min - max, n, the null beside it)
# environment: PROCS (15), PASSES (9), SECS (0.4), S215B_DIR, SEQERON_BENCH_DIR, RESULTS_DIR as common.sh; BASELABEL (s1: the label of A). Nothing else may run.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
tag=${1:?tag}; cell=${2:?cell}; shift 2
export PROCS=${PROCS:-15} PASSES=${PASSES:-9} SECS=${SECS:-0.4}
export ABAPP CONT PAT D; BASEL=${BASELABEL:-s1}
echo "P1 session $tag cell $cell labels $* procs $PROCS passes $PASSES secs $SECS $(date -u +%Y-%m-%dT%H:%M:%SZ)"
host_line | tee -a "$RESULTS_DIR/results_s215b_host.txt"
quiet; drift "p1_${tag}_start"; i=0
for label in "$@"; do
  export BASE=$(esa_dir "$BASEL") NEW=$(esa_dir "$label") ROWS=$RESULTS_DIR/results_s215b_rows_$tag/$label
  if [ $((i % 2)) -eq 0 ]; then order="ab null"; else order="null ab"; fi
  for mode in $order; do
    quiet; echo "== $label $mode"; "$ANALYSIS/bench/run_s24_ab.sh" "$mode" "$cell"
  done
  i=$((i+1))
done
drift "p1_${tag}_end"; echo ALLDONE
