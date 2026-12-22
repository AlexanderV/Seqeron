#!/usr/bin/env bash
# S2.15 gate row G5.1 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the in-process A/B against the S1 head (the recipe of analysis/bench/abapp, run_s24_ab.sh underneath; the session shape of run_s26_abapp.sh).
# What it measures: for each cell <input>:<kind>:<threads> (kind mem = the in-memory tree, idx = the index behind the facade over a container, file = the facade, Checked) the ratio B / A of the throughput of three operations
# (count of present patterns, locate, count of absent patterns), A = the Esa build of the S1 head, B = the Esa build under test, in ONE process, blocks A B B A; one figure = the median over PROCS processes of the per-process
# median of the block ratios. The null session runs the same cells with B = A = the S1 head. The libsais drift control brackets the session (start, after every 4 cells, end).
#   g5_abapp.sh prepare                          the containers that the S1 builder writes (dna_10m and dna_100m are the ones of S2.5; prot_1m is built here by the S1 Bench) and the pattern files, hashes checked
#   g5_abapp.sh run <tag> <null|ab> [<cell>...]  one session; default cells: dna_10m:mem:1 dna_10m:mem:4 dna_10m:idx:4 dna_10m:file:1 dna_10m:file:4 prot_1m:mem:4 prot_1m:idx:4 dna_100m:idx:4
#                                                rows go to <RESULTS_DIR>/results_s215_g5_rows_<tag>/<null|ab>_<input>_<kind>_t<threads>.txt
#   g5_summarize.py <rows dir> [<rows dir> ...]  (pools the processes of the same cell over the directories: the repeat of a figure below 0.97 is a second directory)
# environment: PROCS (5), PASSES (9), SECS (0.4), S215_DIR, SEQERON_BENCH_DIR, RESULTS_DIR as common.sh. Nothing else may run.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
CONT=$S/g5cont; PAT=$S/pat
case ${1:-} in
prepare)
  mkdir -p "$CONT/work_dna_10m" "$CONT/work_dna_100m" "$CONT/work_prot_1m" "$PAT"
  declare -A SRC=( [dna_10m]=/tmp/stbench/s25/work_dna_10m/out.sesa [dna_100m]=/tmp/stbench/s25/work_dna_100m/out.sesa )
  declare -A REF=( [dna_10m]=21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026 [dna_100m]=d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916 [prot_1m]=e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5 )
  for x in dna_10m dna_100m; do ln -sf "${SRC[$x]}" "$CONT/work_$x/out.sesa"; done
  rm -rf "$S/g5_prot_work"; mkdir -p "$S/g5_prot_work"
  dotnet "$BENCH_S1/SuffixTree.Esa.Bench.dll" sesa build --input "$D/data/prot_1m.txt" --work "$S/g5_prot_work" --label prot_1m --threads 4 --keep true --rss true > "$S/g5_prot_build.out" 2>&1
  cp "$S/g5_prot_work/out.sesa" "$CONT/work_prot_1m/out.sesa"; rm -rf "$S/g5_prot_work"
  for x in dna_10m dna_100m prot_1m; do
    h=$(sha256sum "$CONT/work_$x/out.sesa" | cut -c1-64); echo "$x container sha256 $h $([ "$h" = "${REF[$x]}" ] && echo EQUAL-to-the-reference || echo DIFFERENT)"; [ "$h" = "${REF[$x]}" ] || exit 1
  done
  cp /tmp/stbench/s25/pat/pat_dna_10m.txt /tmp/stbench/s25/pat/pat_prot_1m.txt "$PAT/"
  python3 "$ANALYSIS/bench/abapp/genpat.py" "$D/data/dna_100m.txt" ACGT 20 8 24 200000 20000 100000 215 "$PAT/pat_dna_100m.txt"
  wc -l "$PAT"/pat_*.txt ;;
run)
  tag=${2:?tag}; mode=${3:?null|ab}; shift 3
  cells=("$@"); [ ${#cells[@]} -eq 0 ] && cells=(dna_10m:mem:1 dna_10m:mem:4 dna_10m:idx:4 dna_10m:file:1 dna_10m:file:4 prot_1m:mem:4 prot_1m:idx:4 dna_100m:idx:4)
  export PROCS=${PROCS:-5} PASSES=${PASSES:-9} SECS=${SECS:-0.4}
  export BASE=$ESA_S1 NEW=$ESA_NEW ABAPP CONT PAT ROWS=$RESULTS_DIR/results_s215_g5_rows_$tag
  quiet; echo "G5 session $tag $mode head $(head_label) cells ${cells[*]} procs $PROCS passes $PASSES secs $SECS"
  drift "g5_${tag}_${mode}_start"; n=0
  for c in "${cells[@]}"; do
    "$ANALYSIS/bench/run_s24_ab.sh" "$mode" "$c"; n=$((n+1))
    [ $((n % 4)) -eq 0 ] && [ $n -lt ${#cells[@]} ] && drift "g5_${tag}_${mode}_mid$n"
  done
  drift "g5_${tag}_${mode}_end"; echo ALLDONE ;;
*) echo "usage: see the header of $0" >&2; exit 2 ;;
esac
