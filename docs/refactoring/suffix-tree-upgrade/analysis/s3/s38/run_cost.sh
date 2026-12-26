#!/usr/bin/env bash
# ST-S3 work package S3.8, rows R3, R4, R6 and R18: one cell of the plain probe (analysis/s3/s38/probe) in fresh processes, a result file per process (a finished file is skipped, so that the run resumes after a restart of the machine).
#   modes: build (the three writers per symbol: row R3), list (listing through DOCARRAY against the slice form: row R4 a), docof (DocumentOf through DOCBITS against the binary search: row R4 b), count (a stored count read, cold: row R4 c; the page cache of the
#   container is dropped by this script with `sync; echo 3 > /proc/sys/vm/drop_caches` when the probe asks for it), memory (RssAnon of the builds and the reads above the open index: row R6), cal (the calibration of S3.6: the build benchmark of the S3.6 driver)
#   usage: run_cost.sh <results dir> <build|list|docof|count|memory|cal> <n> <r> [processes (default 3)]
# Needs SEQERON_BENCH_DIR with data/dna_10m.txt, dna_100m.txt, the probe built (build_probe.sh), S36_WORK on a disk with room, and nothing else of the machine running beside it.
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
OUT=${1:?results dir}; MODE=${2:?build|list|docof|count|memory|cal}; N=${3:?letters}; R=${4:?records}; P=${5:-3}
PROBE=${S38_PROBE_DIR:-$SEQERON_BENCH_DIR/s38probe}
mkdir -p "$OUT"
for p in $(seq 1 "$P"); do
  f="$OUT/${MODE}_n${N}_r${R}_p${p}.txt"
  if [ "$MODE" = cal ]; then
    [ -s "$f" ] && grep -q SUMMARY "$f" && { echo "skip $f"; continue; }
    echo "$(date -u +%FT%TZ) cal process $p start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/progress.log"
    mkdir -p "${S36_WORK:-/tmp}/cal$$"
    dotnet "${S38_CAL_DRIVER:-$SEQERON_BENCH_DIR/s36o/drvbin4}/SuffixTree.Esa.Tests.dll" cost --fasta "${S38_CAL_FASTA:-$SEQERON_BENCH_DIR/s36o/fa/c_1e7_r1e3.fa}" --work "${S36_WORK:-/tmp}/cal$$" --rounds 5 --warm 1 > "$f" 2>&1
    rm -rf "${S36_WORK:-/tmp}/cal$$"
    grep -h "SUMMARY" "$f" | sed "s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g"
    continue
  fi
  [ -s "$f" ] && grep -q VERDICT "$f" && { echo "skip $f"; continue; }
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) $MODE n=$N r=$R process $p start load $(cut -d' ' -f1 /proc/loadavg) free_gb $(df -BG --output=avail / | tail -1 | tr -d ' G')" | tee -a "$OUT/progress.log"
  if [ "$MODE" = count ]; then
    flag="${S36_WORK:-/tmp}/drop-cache-$$-$p.flag"
    S38_DROP_CACHE_FILE="$flag" dotnet "$PROBE/S38Probe.dll" "$MODE" --n "$N" --r "$R" > "$f" 2>&1 &
    pid=$!
    while kill -0 "$pid" 2> /dev/null; do
      if [ -e "$flag" ]; then sync; echo 3 > /proc/sys/vm/drop_caches; rm -f "$flag"; echo "page cache dropped at $(date -u +%FT%TZ)" >> "$f"; fi
      sleep 0.2
    done
    wait "$pid"
  else
    dotnet "$PROBE/S38Probe.dll" "$MODE" --n "$N" --r "$R" > "$f" 2>&1
  fi
  echo "$(date -u +%FT%TZ) $MODE n=$N r=$R process $p rc=$?" | tee -a "$OUT/progress.log"
  sed -i "s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$f"
  grep -h "S38-" "$f" | grep -v INPUT
done
