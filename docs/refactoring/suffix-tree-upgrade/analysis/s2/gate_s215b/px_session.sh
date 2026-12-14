#!/usr/bin/env bash
# S2.15b, the rows added after the run (PROGRESS-S2.md, "S2.15b rows added after the run"): the locate-only in-process A/B with many processes. One process = LocateProbe (this directory; two load contexts, blocks A B B A,
# one operation, THREADS threads, PASSES blocks of SECS seconds, the figure of the process = the median of the block ratios B / A exactly as abapp computes it) = about 20 s for locate at 0.4 s, so that 60 processes
# are 20 minutes: the resolution of the median over 60 processes is about 0.6 % where 15 processes of abapp give 1.1 %.
#   px_session.sh <tag> <op> <threads> <procs> <label>...     A = the S1 head ($BASELABEL, default s1), B = $S/esa_<label>; for every label the reading and, beside it, the null (A = B = the S1 head), the order of the pair
#                                                             alternating; rows go to $RESULTS_DIR/results_s215b_px_<tag>/<label>/{ab,null}_<op>_t<threads>.txt (every process: "# proc i", the SIZEOF, EXACT and PROBE lines)
#   px_summarize.py <rows dir>...                             the table: figure = the median over the processes of the per-process median, q25 - q75, min - max, n, the null beside it, the bytes per call and the gen0 collections per second
# environment: SPEC_TEXT (the text of the in-memory tree, default $D/data/prot_1m.txt), PATFILE (default $PAT/pat_prot_1m.txt), PASSES (9), SECS (0.4), PXENV (extra environment of the processes, e.g. "DOTNET_TieredPGO=0"; written in the rows), BASELABEL.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
tag=${1:?tag}; op=${2:?op}; th=${3:?threads}; procs=${4:?procs}; shift 4
PASSES=${PASSES:-9}; SECS=${SECS:-0.4}; BASEL=${BASELABEL:-s1}; TEXT=${SPEC_TEXT:-$D/data/prot_1m.txt}; PATF=${PATFILE:-$PAT/pat_prot_1m.txt}; PROBE=$S/probe/LocateProbe.dll
echo "PX session $tag op $op threads $th procs $procs labels $* passes $PASSES secs $SECS env '${PXENV:-}' $(date -u +%Y-%m-%dT%H:%M:%SZ)"
host_line | tee -a "$RESULTS_DIR/results_s215b_host.txt"
quiet; drift "px_${tag}_start"; i=0
for label in "$@"; do
  dir=$RESULTS_DIR/results_s215b_px_$tag/$label; mkdir -p "$dir"
  if [ $((i % 2)) -eq 0 ]; then order="ab null"; else order="null ab"; fi
  for mode in $order; do
    quiet; echo "== $label $mode $(date -u +%H:%M:%SZ)"; out=$dir/${mode}_${op}_t${th}.txt
    echo "# env '${PXENV:-}' A $BASEL B $label mode $mode procs $procs" >> "$out"
    A=$(esa_dir "$BASEL"); B=$(esa_dir "$label"); [ "$mode" = null ] && B=$A
    for p in $(seq 1 "$procs"); do
      echo "# proc $p" >> "$out"
      env ${PXENV:-} dotnet "$PROBE" "$PATF" "$op" "$th" "$SECS" "$PASSES" "$A|mem:$TEXT" "$B|mem:$TEXT" | grep -E '^(SIZEOF|EXACT|PROBE)' >> "$out"
    done
  done
  i=$((i+1))
done
drift "px_${tag}_end"; echo ALLDONE
