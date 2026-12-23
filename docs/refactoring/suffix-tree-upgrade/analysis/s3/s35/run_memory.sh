#!/usr/bin/env bash
# ST-S3 work package S3.5, row R7: the peak of RssAnon during the seeding of 10^6 reads over an opened container of 10^8 symbols, by the peak sampler (every 10 ms, one handle and one buffer) inside the [Explicit] tests of
# SeedMemoryTests; one fresh process per figure and repeat, re-seeding off and with factor 1.5. The container is checked against its SHA-256 of analysis/s1b-handoff/reference_hashes.tsv first.
#   usage: run_memory.sh <results dir> <processes> <container>
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; N=${2:?processes}; C=${3:?container}
mkdir -p "$OUT"; cd "$REPO" || exit 2
# the result files carry no path of this machine
clean() { sed -i "s#$REPO#<repo>#g; s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$1"; }
sha=$(sha256sum "$C" | cut -d' ' -f1)
grep -q "$sha" docs/refactoring/suffix-tree-upgrade/analysis/s1b-handoff/reference_hashes.tsv && echo "container SHA-256 $sha is in reference_hashes.tsv" | tee "$OUT/memory_container.txt" || { echo "container SHA-256 $sha is NOT in reference_hashes.tsv" | tee "$OUT/memory_container.txt"; exit 3; }
export S35_CONTAINER="$C"
for t in RssAnon_AtMost320MB_For1e6Reads RssAnon_AtMost320MB_For1e6Reads_WithReseeding; do
  for p in $(seq 1 "$N"); do
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) $t process $p start load $(cut -d' ' -f1 /proc/loadavg) head $(git rev-parse --short=9 HEAD)" | tee -a "$OUT/memory_progress.log"
    dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo --filter "FullyQualifiedName=SuffixTree.Esa.Tests.S3.Seeds.SeedMemoryTests.$t" \
      --logger "console;verbosity=detailed" > "$OUT/memory_${t}_p$p.txt" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) $t process $p rc=$rc" | tee -a "$OUT/memory_progress.log"
    clean "$OUT/memory_${t}_p$p.txt"
    grep -h "S35-MEM" "$OUT/memory_${t}_p$p.txt" | sort -u | sed "s#^ *#p$p #" | tee -a "$OUT/memory_cells.tsv"
  done
done
