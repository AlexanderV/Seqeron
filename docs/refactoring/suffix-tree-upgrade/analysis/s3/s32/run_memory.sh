#!/usr/bin/env bash
# ST-S3 work package S3.2, row R5 (G4): RssAnon unchanged by the strand queries. Runs the [Explicit] measurement test StrandMemoryTests in fresh processes over a container of 10^8 symbols:
# process 0 builds the container (kept outside the repository, S32_CONTAINER_1E8) and measures as well (its figure is listed, and carries the memory that the builder left behind), processes 1 .. N
# open the existing container (the figures of the row). Needs SEQERON_BENCH_DIR with data/dna_100m.txt, a built test project and about 2 GB of disk for the container.
#   usage: run_memory.sh <results dir> <container path> [processes after the build (default 3)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-/root/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; export S32_CONTAINER_1E8=${2:?container path}; N=${3:-3}
mkdir -p "$OUT"; cd "$REPO" || exit 2
for p in $(seq 0 "$N"); do
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) process $p start load $(cut -d' ' -f1 /proc/loadavg) container exists: $([ -f "$S32_CONTAINER_1E8" ] && echo yes || echo no)" | tee -a "$OUT/memory_progress.log"
  dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~StrandMemoryTests" \
    --logger "console;verbosity=detailed" > "$OUT/memory_p$p.txt" 2>&1
  rc=$?; echo "$(date -u +%FT%TZ) process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
  grep -h "S32-MEM" "$OUT/memory_p$p.txt" | sort -u | tee -a "$OUT/memory_progress.log"
done
