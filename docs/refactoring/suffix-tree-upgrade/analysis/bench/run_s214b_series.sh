#!/bin/bash
# S2.14b: one Bench build with the time series of its RssAnon next to it (s214b_rss_series.py).
# usage: run_s214b_series.sh <Bench build directory> <text> <label> <out directory> [more `sesa build` options, e.g. --psi false]
# environment: DETAIL=<seconds between the dumps of the large anonymous mappings> (0 = none), THREADS (default 4), POLLIV (default 1.0 s)
# The out directory gets <label>.out (the rows of the build), <label>.poll (the series) and <label>.detail; the work directory is <out>/work_<label> and is left empty for the caller to remove.
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE="$(cd "$(dirname "$0")" && pwd)"
BIN=$1; TEXT=$2; LABEL=$3; OUT=$4; shift 4
WORK="$OUT/work_$LABEL"; mkdir -p "$OUT" "$WORK"
dotnet "$BIN/SuffixTree.Esa.Bench.dll" sesa build --input "$TEXT" --work "$WORK" --threads "${THREADS:-4}" --keep false --label "$LABEL" "$@" > "$OUT/$LABEL.out" 2>&1 &
PID=$!
python3 "$HERE/s214b_rss_series.py" $PID "$OUT/$LABEL.poll" "${POLLIV:-1.0}" "${DETAIL:-0}" "$OUT/$LABEL.detail" &
PP=$!
wait $PID; RC=$?
wait $PP
echo "EXIT $RC" >> "$OUT/$LABEL.out"
