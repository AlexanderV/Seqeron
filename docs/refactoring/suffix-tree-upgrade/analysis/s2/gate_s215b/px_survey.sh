#!/usr/bin/env bash
# S2.15b, the rows added after the run (row P1s): the locate-only in-process A/B (px_session.sh, LocateProbe) over SEVERAL heads in one session with ONE null block at the start and ONE at the end
# (PROCS processes each, so 2 x PROCS null processes per session), the heads in the order given. One block = PROCS processes of one side pair; the heads are read in the order of the history.
#   px_survey.sh <tag> <op> <threads> <procs> <label>...     rows: $RESULTS_DIR/results_s215b_px_<tag>/<label>/ab_<op>_t<threads>.txt and <tag>/null/{null_a,null_b}... (the two null blocks go to labels
#                                                            "null_start" and "null_end", mode null, so that px_summarize.py shows them as readings of the S1 head against itself)
# environment as px_session.sh.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
tag=${1:?tag}; op=${2:?op}; th=${3:?threads}; procs=${4:?procs}; shift 4
PASSES=${PASSES:-9}; SECS=${SECS:-0.4}; BASEL=${BASELABEL:-s1}; TEXT=${SPEC_TEXT:-$D/data/prot_1m.txt}; PATF=${PATFILE:-$PAT/pat_prot_1m.txt}; PROBE=$S/probe/LocateProbe.dll
echo "PX survey $tag op $op threads $th procs $procs labels $* passes $PASSES secs $SECS env '${PXENV:-}' $(date -u +%Y-%m-%dT%H:%M:%SZ)"
host_line | tee -a "$RESULTS_DIR/results_s215b_host.txt"
block() { # <rows label> <A label> <B label> <mode name for the file>
  local rl=$1 al=$2 bl=$3 mode=$4 dir=$RESULTS_DIR/results_s215b_px_$tag/$1; mkdir -p "$dir"; local out=$dir/${mode}_${op}_t${th}.txt
  quiet; echo "== $rl $mode $(date -u +%H:%M:%SZ)"; echo "# env '${PXENV:-}' A $al B $bl mode $mode procs $procs" >> "$out"
  for p in $(seq 1 "$procs"); do echo "# proc $p" >> "$out"; env ${PXENV:-} dotnet "$PROBE" "$PATF" "$op" "$th" "$SECS" "$PASSES" "$(esa_dir "$al")|mem:$TEXT" "$(esa_dir "$bl")|mem:$TEXT" | grep -E '^(SIZEOF|EXACT|PROBE)' >> "$out"; done
}
quiet; drift "px_${tag}_start"
block null_start "$BASEL" "$BASEL" null
n=0
for label in "$@"; do
  block "$label" "$BASEL" "$label" ab; n=$((n+1))
  [ $((n % 4)) -eq 0 ] && [ $n -lt $# ] && drift "px_${tag}_mid$n"
done
block null_end "$BASEL" "$BASEL" null
drift "px_${tag}_end"; echo ALLDONE
