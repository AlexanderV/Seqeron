#!/usr/bin/env bash
# ST-S3 work package S3.3, rows R4 and R16: the cost of the wide MEM (and of the span form of the strand overloads) in fresh processes. Runs the [Explicit] measurement test WideCostTests once per process, with the
# build server shut down before each, alternating the int walk A, the wide walk B and the null (A again) in every round (7 rounds after 2 warm-up rounds by default), and prints the median over the processes of the
# ratios with their min and max (aggregate_cost.py). Needs SEQERON_BENCH_DIR with data/dna_10m.txt and queries/dna_10m.memq100k.txt, and a built test project.
#   usage: run_cost.sh <results dir> [processes (default 3)] [timed rounds per process (default 7)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; N=${2:-3}; export S33_COST_ROUNDS=${3:-7}
mkdir -p "$OUT"; cd "$REPO" || exit 2
for p in $(seq 1 "$N"); do
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) process $p start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/cost_progress.log"
  dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~WideCostTests" \
    --logger "console;verbosity=detailed" > "$OUT/cost_p$p.txt" 2>&1
  rc=$?; echo "$(date -u +%FT%TZ) process $p rc=$rc" | tee -a "$OUT/cost_progress.log"
done
python3 "$HERE/aggregate_cost.py" "$OUT" > "$OUT/cost_summary.txt"; cat "$OUT/cost_summary.txt"
