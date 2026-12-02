#!/usr/bin/env bash
# The builds of the arms of the session of work package S2.9: the Bench of the S1 head 56456a72 (worktree $S1, made by the recipe of PROGRESS-S2.md "Rebuild after a container reset") to $W/bin_s1, and the Bench of the head that is checked out in the repository to
# $W/bin_<label> (label: h for the head, p2 for the head with part 2 of S2.9). The abapp client and the containers are those of S2.5b / S2.5c under /tmp/stbench/s25.
#   usage: setup_s29_builds.sh <label | s1>        environment: W (default /tmp/stbench/s29), S1 (default /tmp/stbench/s25b/wt_s1)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
W=${W:-/tmp/stbench/s29}
S1=${S1:-/tmp/stbench/s25b/wt_s1}
label=${1:?label: s1 or the label of the head}
mkdir -p "$W"
if [ "$label" = s1 ]; then
  src=$S1; out=$W/bin_s1
else
  src=$REPO; out=$W/bin_$label
fi
rm -rf "$out"
cd "$src" || exit 2
echo "$(date -u +%T) build the Bench at $(git rev-parse --short=8 HEAD) of $src -> $out"
dotnet build apps/SuffixTree.Esa.Bench/SuffixTree.Esa.Bench.csproj -c Release -o "$out" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3
echo "ALLDONE $label $(git rev-parse --short=8 HEAD)"
