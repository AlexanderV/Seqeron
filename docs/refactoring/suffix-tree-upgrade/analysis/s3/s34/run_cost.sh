#!/usr/bin/env bash
# ST-S3 work package S3.4, rows R4 and R7 (a): the rate of the matching-statistics walk and the rule of the one loop in fresh processes. Runs the [Explicit] measurement tests of MsCostTests, one test case per process,
# with the build server shut down before each: per size (dna_10m, dna_100m) the rate through the public Stream with a struct sink, the null (the same walk again), Fill, the interface form and Fill with counts, then the array loop against
# Fill, alternating in every round (7 rounds after 2 warm-up rounds by default); prints the median over the processes of every figure with min and max (aggregate_cost.py). Needs SEQERON_BENCH_DIR with data/dna_10m.txt and data/dna_100m.txt
# and a built test project.
#   usage: run_cost.sh <results dir> [processes (default 3)] [timed rounds per process (default 7)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; N=${2:-3}; export S34_COST_ROUNDS=${3:-7}
mkdir -p "$OUT"; cd "$REPO" || exit 2
for p in $(seq 1 "$N"); do
  for case in "Rate_AtLeast1_5M_At1e7_And0_8M_At1e8(\"dna_10m.txt\",1.5d)" "Rate_AtLeast1_5M_At1e7_And0_8M_At1e8(\"dna_100m.txt\",0.8d)" "ArrayLoop_AgainstFill_TheRuleOfTheOneLoop(\"dna_10m.txt\")" "ArrayLoop_AgainstFill_TheRuleOfTheOneLoop(\"dna_100m.txt\")"; do
    tag=$(echo "$case" | sed -E 's/[^A-Za-z0-9_]+/_/g')
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) process $p $case start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/cost_progress.log"
    dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~MsCostTests&Name~${case%%(*}&Name~$(echo "$case" | grep -o 'dna_[0-9]*m')" \
      --logger "console;verbosity=detailed" > "$OUT/cost_p${p}_${tag}.txt" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) process $p $case rc=$rc" | tee -a "$OUT/cost_progress.log"
  done
done
python3 "$HERE/aggregate_cost.py" "$OUT" > "$OUT/cost_summary.txt"; cat "$OUT/cost_summary.txt"
