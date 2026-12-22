#!/usr/bin/env bash
# ST-S3 work package S3.4, rows R5 and R7 (c): RssAnon of the chunked walk of a 1 % query of 10^7 symbols (or of half the text, for a smaller container) over a container, by the peak sampler (every 10 ms) inside the [Explicit]
# test MsMemoryTests; one fresh process per container and repeat; the line S34-MEM of each process is collected in memory_cells.tsv.
#   usage: run_memory.sh <results dir> <processes> <container> [<container> ...]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; N=${2:?processes}; shift 2
mkdir -p "$OUT"; cd "$REPO" || exit 2
for c in "$@"; do
  for p in $(seq 1 "$N"); do
    dotnet build-server shutdown > /dev/null 2>&1
    export S34_CONTAINER="$c"
    tag=$(basename "$c" .sesa)
    echo "$(date -u +%FT%TZ) $tag process $p start load $(cut -d' ' -f1 /proc/loadavg)" | tee -a "$OUT/memory_progress.log"
    dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName~MsMemoryTests&Name~RssAnon" \
      --logger "console;verbosity=detailed" > "$OUT/memory_${tag}_p$p.txt" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) $tag process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
    grep -h "S34-MEM" "$OUT/memory_${tag}_p$p.txt" | sort -u | sed "s#^#${tag} p$p #" | tee -a "$OUT/memory_cells.tsv"
  done
done
