#!/usr/bin/env bash
# S2.15b rows P2x (burst part): the cost of one locate call at ONE thread, in bursts of K calls (LocateProbe burst mode), A = the S1 head, B = the head <label>, and beside it the null (A = B = the S1 head).
# A burst is timed with the performance counter and costs K calls; the bursts of A and B alternate A B B A; the minimum, the 5th, 25th percentile and the median of the ROUNDS x 2 bursts of a side are the per-call cost
# when nothing perturbs it (a virtual machine perturbs a pass of 0.3 s by +-10 %, a burst of 0.2 ms rarely). The figure of a process is the ratio of the speeds B / A at each quantile; the rows of PROCS processes are summarized
# by p2_burst_summarize.py (median over the processes of each quantile's ratio, min - max).
#   p2_burst.sh <tag> <label> [<procs, default 10>]     rows: $RESULTS_DIR/results_s215b_p2_burst_<tag>/<label>/{ab,null}.txt
# environment: K (500), ROUNDS (4000), PXENV (extra environment, e.g. DOTNET_TieredPGO=0), OP (locate), BASELABEL (s1). Nothing else may run.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
tag=${1:?tag}; label=${2:?label}; procs=${3:-10}; K=${K:-500}; ROUNDS=${ROUNDS:-4000}; OP=${OP:-locate}; BASEL=${BASELABEL:-s1}
PROBE=$S/probe/LocateProbe.dll; TEXT=$D/data/prot_1m.txt; dir=$RESULTS_DIR/results_s215b_p2_burst_$tag/$label; mkdir -p "$dir"
echo "P2 burst $tag $label procs $procs K $K rounds $ROUNDS op $OP env '${PXENV:-}' $(date -u +%Y-%m-%dT%H:%M:%SZ)"; host_line | tee -a "$RESULTS_DIR/results_s215b_host.txt"
quiet; drift "p2_burst_${tag}_start"
for mode in ab null; do
  A=$(esa_dir "$BASEL"); B=$(esa_dir "$label"); [ "$mode" = null ] && B=$A
  out=$dir/$mode.txt; echo "# env '${PXENV:-}' A $BASEL B $label mode $mode K $K rounds $ROUNDS" >> "$out"
  quiet
  for p in $(seq 1 "$procs"); do echo "# proc $p" >> "$out"; env ${PXENV:-} dotnet "$PROBE" burst "$PAT/pat_prot_1m.txt" "$OP" "$K" "$ROUNDS" "$A|mem:$TEXT" "$B|mem:$TEXT" | grep -E '^BURST' >> "$out"; done
done
drift "p2_burst_${tag}_end"; echo ALLDONE
