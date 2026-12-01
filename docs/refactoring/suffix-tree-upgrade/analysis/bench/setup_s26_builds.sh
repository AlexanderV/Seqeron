#!/usr/bin/env bash
# The build of the arm "new" of the measurement session of work package S2.6 at the head that is checked out in the repository (the arm "base" is the S1 head 56456a72, built to $W/esa_base by the recipe of PROGRESS-S2.md "Rebuild after a container reset"; the client abapp
# and the containers and pattern files are those of S2.5b / S2.5c under $W).
#   usage: setup_s26_builds.sh        environment: W (default /tmp/stbench/s25)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
W=${W:-/tmp/stbench/s25}
[ -d "$W/esa_new" ] && rm -rf "$W/esa_new_prev" && mv "$W/esa_new" "$W/esa_new_prev"
cd "$REPO" || exit 2
echo "$(date -u +%T) build the Esa at $(git rev-parse --short=8 HEAD) -> $W/esa_new"
dotnet build src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj -c Release -o "$W/esa_new" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3
[ -d "$W/abapp" ] || dotnet build "$HERE/abapp/abapp.csproj" -c Release -o "$W/abapp" --nologo -v q 2>&1 | grep -E "error|Elapsed" | head -3
echo "ALLDONE $(git rev-parse --short=8 HEAD)"
