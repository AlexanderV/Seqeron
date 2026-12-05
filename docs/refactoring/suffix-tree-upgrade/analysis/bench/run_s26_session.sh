#!/usr/bin/env bash
# The abapp session of work package S2.6 (the matrix of the brief): for every cell <input>:<kind>:<threads> the S1 head 56456a72 against the code (ab), then the S1 head against itself (null), in the same session, 5 processes per
# cell and mode, 9 blocks of 0.6 s per operation; the libsais drift control at the start, after every 4 cells and at the end. Rows in $ROWS, the log on stdout.
#   usage: run_s26_session.sh <tag> <cell>...
#   environment: W (default /tmp/stbench/s25: esa_base, esa_new, abapp, pat, work_<input>/out.sesa), ROWS, PROCS PASSES SECS
set -u
B=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${W:-/tmp/stbench/s25}
tag=$1; shift
export PROCS=${PROCS:-5} PASSES=${PASSES:-9} SECS=${SECS:-0.6}
export BASE=$W/esa_base NEW=${NEWDIR:-$W/esa_new} ABAPP=$W/abapp CONT=$W PAT=$W/pat ROWS=${ROWS:-/tmp/stbench/s26/abapp_$tag} D=${D:-/tmp/stbench}
export DRIFT_OUT=${DRIFT_OUT:-/tmp/stbench/s26/drift_$tag.tsv}
"$B/drift_s25b.sh" "${tag}_start"
n=0
for c in "$@"; do
  "$B/run_s24_ab.sh" ab "$c"
  "$B/run_s24_ab.sh" null "$c"
  n=$((n+1))
  if [ $((n % 4)) -eq 0 ]; then "$B/drift_s25b.sh" "${tag}_mid$n"; fi
done
"$B/drift_s25b.sh" "${tag}_end"
echo ALLDONE
