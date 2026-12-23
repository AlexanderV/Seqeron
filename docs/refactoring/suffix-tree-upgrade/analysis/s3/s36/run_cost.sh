#!/usr/bin/env bash
# ST-S3 work package S3.6, row R4: the build of a collection against the separator-free build, one cell (n symbols, r records) in 3 fresh processes of the plain probe (7 timed rounds after 2 warm-ups, A, B and the null A' alternating in each).
# Needs SEQERON_BENCH_DIR with data/dna_10m.txt, dna_100m.txt (and dna_1000m.txt for 5 x 10^8), the probe built (build_probe.sh) and nothing else of the machine running beside it.
#   usage: run_cost.sh <results dir> <n> <r> [processes (default 3)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT=${1:?results dir}; N=${2:?symbols}; R=${3:?records}; P=${4:-3}
PROBE=${S36_PROBE_DIR:-$SEQERON_BENCH_DIR/s36probe}
mkdir -p "$OUT"
for p in $(seq 1 "$P"); do
  f="$OUT/cost_n${N}_r${R}_p${p}.txt"
  [ -s "$f" ] && grep -q S36-COST-VERDICT "$f" && { echo "skip $f"; continue; }
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) cost n=$N r=$R process $p start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/cost_progress.log"
  dotnet "$PROBE/S36Probe.dll" cost --n "$N" --r "$R" > "$f" 2>&1
  echo "$(date -u +%FT%TZ) cost n=$N r=$R process $p rc=$?" | tee -a "$OUT/cost_progress.log"
  sed -i "s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$f"
  grep -h "S36-COST " "$f"
done
python3 "$HERE/aggregate_cost.py" "$OUT" > "$OUT/cost_summary.txt"; cat "$OUT/cost_summary.txt"
