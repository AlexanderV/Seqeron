#!/usr/bin/env bash
# Builds the plain probe of S3.8 (probe/S38Probe.csproj) into <out dir> (default $SEQERON_BENCH_DIR/s38probe), in Release, from the checkout that holds this script.
set -eu
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT=${1:-${SEQERON_BENCH_DIR:?SEQERON_BENCH_DIR}/s38probe}
dotnet build "$HERE/probe/S38Probe.csproj" -c Release --nologo -p:NuGetAudit=false -o "$OUT" 2>&1 | tail -3
