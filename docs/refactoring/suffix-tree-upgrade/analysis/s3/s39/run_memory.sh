#!/usr/bin/env bash
# ST-S3 work package S3.9, row R12 (a): the peak of RssAnon of the streaming call at 10^7 anchors, by the peak sampler inside the [Explicit] test MatchChainingMemoryTests.RssAnon_PeakSampler_AtMost320MB_At1e7Anchors; one fresh process per cell
# and repeat. The cells: i (2 groups of 5 x 10^6), ii (16 groups of 625,000), iii (the pooled model, 2 groups), iv (the largest single group that the default budget allows).
#   usage: run_memory.sh <results dir> [processes (default 3)] [cells (default "i ii iii iv")]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; P=${2:-3}; CELLS=${3:-"i ii iii iv"}
mkdir -p "$OUT"; cd "$REPO" || exit 2
clean() { sed -i "s#$REPO#<repo>#g; s#$HOME#<home>#g" "$1"; }
for cell in $CELLS; do
  for p in $(seq 1 "$P"); do
    f="$OUT/memory_${cell}_p${p}.txt"
    [ -s "$f" ] && grep -q "S39-MEM cell=$cell " "$f" && { echo "skip $f"; continue; }
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) memory cell $cell process $p start load $(cut -d' ' -f1 /proc/loadavg) head $(git rev-parse --short=9 HEAD)" | tee -a "$OUT/memory_progress.log"
    S39_CELL="$cell" dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo \
      --filter "FullyQualifiedName=SuffixTree.Esa.Tests.S3.Chaining.MatchChainingMemoryTests.RssAnon_PeakSampler_AtMost320MB_At1e7Anchors" --logger "console;verbosity=detailed" > "$f" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) memory cell $cell process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
    clean "$f"
    grep -h "S39-MEM" "$f" | sort -u | sed "s#^ *#p$p #" | tee -a "$OUT/memory_cells.tsv"
  done
done
