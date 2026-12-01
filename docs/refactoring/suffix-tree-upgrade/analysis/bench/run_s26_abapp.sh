#!/usr/bin/env bash
# One abapp session of work package S2.6 (the method of S2.4 - S2.5c, run_s24_ab.sh): cells of <input>:<kind>:<threads>, 5 processes per cell, 9 blocks of 0.6 s per operation, the S1 head 56456a72 against the code (or, for the null, against itself), the libsais drift control at the start, after every
# 8 cells and at the end.
#   usage: run_s26_abapp.sh <tag> <null|ab> <cell>...
#   environment: W (the build directory, default /tmp/stbench/s25), NEWDIR (the Esa build under test, default $W/esa_new), ROWS (default /tmp/stbench/s26/abapp_<tag>), PROCS PASSES SECS (5, 9, 0.6)
set -u
B=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${W:-/tmp/stbench/s25}
tag=$1; mode=$2; shift 2
export PROCS=${PROCS:-5} PASSES=${PASSES:-9} SECS=${SECS:-0.6}
export BASE=$W/esa_base NEW=${NEWDIR:-$W/esa_new} ABAPP=$W/abapp CONT=$W PAT=$W/pat ROWS=${ROWS:-/tmp/stbench/s26/abapp_$tag}
export DRIFT_OUT=${DRIFT_OUT:-/tmp/stbench/s26/drift_$tag.tsv}
"$B/drift_s25b.sh" "${tag}_start"
n=0
for c in "$@"; do
  "$B/run_s24_ab.sh" "$mode" "$c"
  n=$((n+1))
  if [ $((n % 8)) -eq 0 ]; then "$B/drift_s25b.sh" "${tag}_mid$n"; fi
done
"$B/drift_s25b.sh" "${tag}_end"
echo ALLDONE
