#!/usr/bin/env bash
# ST-S3 work package S3.3, row R5 (G4): RssAnon of the wide walk of a 1 % query of 10^7 symbols in chunks over a container of 10^8 and of 5 x 10^8 symbols. Runs the [Explicit] measurement test WideMemoryTests
# in fresh processes with the peak sampler (every 10 ms) inside. The containers are built outside the repository by the public builder (the Bench program `sesa build`) and named here.
#   usage: run_memory.sh <results dir> <container 1e8> <container 5e8> [processes (default 3)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; export S33_CONTAINER_1E8=${2:?container 1e8}; export S33_CONTAINER_5E8=${3:?container 5e8}; N=${4:-3}
mkdir -p "$OUT"; cd "$REPO" || exit 2
for p in $(seq 1 "$N"); do
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) process $p start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/memory_progress.log"
  dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~WideMemoryTests" \
    --logger "console;verbosity=detailed" > "$OUT/memory_p$p.txt" 2>&1
  rc=$?; echo "$(date -u +%FT%TZ) process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
  grep -h "S33-MEM" "$OUT/memory_p$p.txt" | sort -u | tee -a "$OUT/memory_progress.log"
done
