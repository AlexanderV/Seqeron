#!/usr/bin/env bash
# The S1 gate rows of work package S2.5b (run_1b9_gate.sh), the S1 head 56456a72 (arm base) and the code under test (arm new) interleaved by round, one fresh process per arm and round, the order of the arms flipped every round.
# Builds (see the header of run_1b9_gate.sh): $W/gate_base and $W/gate_new (gate1b9 over the Esa build of the arm), $W/bin_base_c and $W/bin_new (Esa.Bench), $W/esa_base and $W/esa_new (the Esa builds), $W = /tmp/stbench/s25.
#   usage: run_s25b_gate.sh <out dir> <group> <rounds> <args of the group of run_1b9_gate.sh without the repeats>   (group: build | query | nav | open ; open takes <container> <input> [cold])
#   the raw files are <out dir>/raw_base.tsv and raw_new.tsv; summarize_s23_gate.py <base> <new> makes the table.
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${W:-/tmp/stbench/s25}
out=$1; group=$2; rounds=$3; shift 3
mkdir -p "$out"
run_arm() {
  local arm=$1; shift
  local gate=$W/gate_$arm bench=$W/bin_new esa=$W/esa_new
  if [ "$arm" = base ]; then bench=$W/bin_base_c; esa=$W/esa_base; fi
  GATE_BIN=$gate BENCH_BIN=$bench ESA_BIN=$esa RAW=$out/raw_$arm.tsv OUT=$W/b9 "$HERE/run_1b9_gate.sh" "$@" > /dev/null
}
for r in $(seq 1 "$rounds"); do
  if [ $((r % 2)) -eq 1 ]; then order="base new"; else order="new base"; fi
  for arm in $order; do
    case $group in
      build) input=$1; run_arm $arm build "$input" 1 ;;
      query) input=$1; run_arm $arm query "$input" 1 ;;
      nav) input=$1; op=$2; run_arm $arm nav "$input" "$op" 1 ;;
      open) container=$1; input=$2; cold=${3:-}; run_arm $arm open "$container" "$input" 1 $cold ;;
      *) echo "unknown group $group" >&2; exit 2 ;;
    esac
  done
done
echo "done $group $* $rounds rounds"
