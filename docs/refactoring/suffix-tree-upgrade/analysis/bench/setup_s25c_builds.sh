#!/usr/bin/env bash
# The builds of the measurement sessions of work package S2.5c at the head that is checked out in the repository (arm "new"), and the ones of the S1 head that need the gate app (arm "base"; the Esa and Bench builds of the S1 head and the S2.4 head
# and abapp exist from S2.5b: see the header of run_1b9_gate.sh and PROGRESS-S2.md for the rebuild after a container reset). The previous builds of the arm "new" are kept as *_prev.
#   usage: setup_s25c_builds.sh        environment: W (default /tmp/stbench/s25), S1WT (a worktree of the S1 head 56456a72 with s25b_base_container.patch applied, default /tmp/stbench/s25b/wt_s1)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
W=${W:-/tmp/stbench/s25}
for d in esa_new bin_new gate_new; do [ -d "$W/$d" ] && rm -rf "$W/${d}_prev" && mv "$W/$d" "$W/${d}_prev"; done
b() { echo "$(date -u +%T) build $1 -> $2"; dotnet build "$1" -c Release -o "$2" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3; }
cd "$REPO" || exit 2
b src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj "$W/esa_new"
b apps/SuffixTree.Esa.Bench/SuffixTree.Esa.Bench.csproj "$W/bin_new"
dotnet build "$HERE/gate1b9/Gate1b9.csproj" -c Release -p:EsaDir="$W/esa_new" -o "$W/gate_new" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3
if [ ! -d "$W/gate_base" ]; then
  dotnet build "$HERE/gate1b9/Gate1b9.csproj" -c Release -p:EsaDir="$W/esa_base" -o "$W/gate_base" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3
fi
[ -d "$W/abapp" ] || b "$HERE/abapp/abapp.csproj" "$W/abapp"
echo "ALLDONE $(git rev-parse --short=8 HEAD)"
