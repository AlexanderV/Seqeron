#!/usr/bin/env bash
# Builds the plain probe of S3.6 (probe/S36Probe.csproj) into <out dir> (default $SEQERON_BENCH_DIR/s36probe), in Release, from the checkout that holds this script.
set -eu
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT=${1:-${SEQERON_BENCH_DIR:?SEQERON_BENCH_DIR}/s36probe}
dotnet build "$HERE/probe/S36Probe.csproj" -c Release --nologo -o "$OUT" 2>&1 | tail -3
