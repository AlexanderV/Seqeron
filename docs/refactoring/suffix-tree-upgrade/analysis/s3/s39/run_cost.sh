#!/usr/bin/env bash
# ST-S3 work package S3.9, row R7 (G3): the time of MatchChaining.Cluster against the Genomics clusterer on 10^6 anchors, by the [Explicit] test MatchChainingCostTests.Time_AtMost2xGenomics_On1e6Anchors; one fresh process per shape and
# repeat (the process runs 2 warm-up rounds and 7 timed rounds with A and B alternating, and a calibration before and after), a result file per process (a finished file is skipped: the run resumes after a restart of the machine).
#   usage: run_cost.sh <results dir> [processes (default 3)] [shapes (default "S1 S2 S3")]
# Needs the test project built in Release (dotnet build tests/SuffixTree/SuffixTree.Esa.Tests -c Release) and nothing else of the machine running beside it.
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
OUT=${1:?results dir}; P=${2:-3}; SHAPES=${3:-"S1 S2 S3"}
mkdir -p "$OUT"; cd "$REPO" || exit 2
clean() { sed -i "s#$REPO#<repo>#g; s#$HOME#<home>#g" "$1"; }
for shape in $SHAPES; do
  for p in $(seq 1 "$P"); do
    f="$OUT/cost_${shape}_p${p}.txt"
    [ -s "$f" ] && grep -q "S39-COST shape=$shape " "$f" && { echo "skip $f"; continue; }
    dotnet build-server shutdown > /dev/null 2>&1
    echo "$(date -u +%FT%TZ) cost $shape process $p start load $(cut -d' ' -f1 /proc/loadavg) head $(git rev-parse --short=9 HEAD)" | tee -a "$OUT/cost_progress.log"
    S39_SHAPE="$shape" dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build --nologo \
      --filter "FullyQualifiedName=SuffixTree.Esa.Tests.S3.Chaining.MatchChainingCostTests.Time_AtMost2xGenomics_On1e6Anchors" --logger "console;verbosity=detailed" > "$f" 2>&1
    rc=$?; echo "$(date -u +%FT%TZ) cost $shape process $p rc=$rc" | tee -a "$OUT/cost_progress.log"
    clean "$f"
    grep -h "S39-COST shape=\|S39-COST calibration" "$f" | sort -u | sed "s#^ *#p$p #"
  done
done
