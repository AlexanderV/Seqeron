#!/usr/bin/env bash
# ST-S3 work package S3.5, row R5: reads per second of seed intervals at 10^8 symbols on one thread and on four, in fresh processes. Runs the [Explicit] tests of SeedCostTests, one test per process, with the build server shut
# down before each (7 timed rounds after 2 warm-up rounds per process; the null and, on one thread, the cost of the positions are in the same line). Prints the median over the processes (aggregate_cost.py). Needs
# SEQERON_BENCH_DIR with data/dna_100m.txt and a built test project; nothing else of the machine may run beside it.
#   usage: run_cost.sh <results dir> [processes (default 3)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; N=${2:-3}
mkdir -p "$OUT"; cd "$REPO" || exit 2
# the result files carry no path of this machine
clean() { sed -i "s#$REPO#<repo>#g; s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$1"; }
for p in $(seq 1 "$N"); do
  for t in ReadsPerSecondPerThread_AtLeast10000_At1e8 ReadsPerSecond_FourThreads_AtLeast30000; do
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) process $p $t start load $(cut -d' ' -f1 /proc/loadavg) head $(git rev-parse --short=9 HEAD)" | tee -a "$OUT/cost_progress.log"
    dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~SeedCostTests.$t" \
      --logger "console;verbosity=detailed" > "$OUT/cost_p${p}_${t}.txt" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) process $p $t rc=$rc" | tee -a "$OUT/cost_progress.log"
    clean "$OUT/cost_p${p}_${t}.txt"
    grep -h "S35-COST" "$OUT/cost_p${p}_${t}.txt" | sort -u
  done
done
python3 "$HERE/aggregate_cost.py" "$OUT" > "$OUT/cost_summary.txt"; cat "$OUT/cost_summary.txt"
