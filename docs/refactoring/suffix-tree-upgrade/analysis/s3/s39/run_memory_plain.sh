#!/usr/bin/env bash
# ST-S3 work package S3.9, row R12 (a), the figure of a plain process (no test host): the same cell code as the explicit test (probe/S39Probe.csproj compiles ChainMemoryProbe.cs of the test project), one fresh process per cell and repeat.
#   usage: run_memory_plain.sh <results dir> [processes (default 3)] [cells (default "i ii iii iv")]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; P=${2:-3}; CELLS=${3:-"i ii iii iv"}
mkdir -p "$OUT"; cd "$REPO" || exit 2
BIN=$(mktemp -d)
trap 'rm -rf "$BIN"' EXIT
dotnet build "$HERE/probe/S39Probe.csproj" -c Release --nologo -p:NuGetAudit=false -o "$BIN" 2>&1 | tail -3
for cell in $CELLS; do
  for p in $(seq 1 "$P"); do
    f="$OUT/memory_plain_${cell}_p${p}.txt"
    [ -s "$f" ] && grep -q "S39-MEM cell=$cell host=plain" "$f" && { echo "skip $f"; continue; }
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) memory plain cell $cell process $p start load $(cut -d' ' -f1 /proc/loadavg) head $(git rev-parse --short=9 HEAD)" | tee -a "$OUT/memory_progress.log"
    dotnet "$BIN/S39Probe.dll" memory "$cell" > "$f" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) memory plain cell $cell process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
    grep -h "S39-MEM cell" "$f" | sed "s#^ *#p$p #" | tee -a "$OUT/memory_cells_plain.tsv"
  done
done
