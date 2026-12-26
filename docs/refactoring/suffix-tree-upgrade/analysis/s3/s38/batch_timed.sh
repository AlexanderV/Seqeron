#!/usr/bin/env bash
# ST-S3 work package S3.8: the whole timed batch of rows R3, R4 and R6 in one resumable script (every unit is one process with a result file; a finished unit is skipped). The calibration of S3.6 runs before and after the cells.
#   usage: batch_timed.sh <results dir>      (SEQERON_BENCH_DIR, S36_WORK and S38_PROBE_DIR as for run_cost.sh; nothing else of the machine may run beside it)
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT=${1:?results dir}
RUN="$HERE/run_cost.sh"
echo "$(date -u +%FT%TZ) batch start" >> "$OUT/progress.log"
bash "$RUN" "$OUT" cal 1 1 3 > /dev/null
for n in 10000000 100000000; do
  for r in 24 1000 100000; do bash "$RUN" "$OUT" build $n $r 3 > /dev/null; done
done
for n in 10000000 100000000; do
  for r in 1000 100000; do bash "$RUN" "$OUT" list $n $r 3 > /dev/null; done
done
bash "$RUN" "$OUT" docof 100000000 100000 3 > /dev/null
bash "$RUN" "$OUT" docof 10000000 100000 3 > /dev/null
bash "$RUN" "$OUT" count 100000000 100000 3 > /dev/null
bash "$RUN" "$OUT" count 10000000 1000 3 > /dev/null
for r in 24 1000 1048575 4194304; do bash "$RUN" "$OUT" memory 100000000 $r 3 > /dev/null; done
bash "$RUN" "$OUT" cal 1 2 3 > /dev/null
echo "$(date -u +%FT%TZ) batch done" >> "$OUT/progress.log"
