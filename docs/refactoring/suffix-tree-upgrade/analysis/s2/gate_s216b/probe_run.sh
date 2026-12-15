#!/bin/bash
# S2.16b measurement script (rows B1, B6b, B7), outside src/ and apps/: ONE build of the builder alone (sesa resume build, four threads, fsync on) under the in-process driver GcProbe (the collector's counters, the phase
# markers with the wall clock, optional probes that force collections from outside the build) and under the two outside samplers: the package's independent sampler (s1b_sampler.py, RssAnon every 100 ms) and
# smaps_sampler.py (the anonymous resident bytes split into the managed heap, [heap], the thread arenas and the rest). The files land in OUT:
#   bench.out (the Bench's rows and markers) bench.err gcprobe.series[.markers|.anchor|.ticks] smaps.series independent.series independent.json run.txt (the command and the environment that was set)
# usage: probe_run.sh --label L --bench BENCH_DLL --probe PROBE_DLL --input TEXT --work DIR --out DIR [--psi false|true] [--resume true|false] [--threads 4] [--probe-args "..."]
#   the environment is the caller's (DOTNET_GCgen0size and the like are set by the caller and recorded in run.txt); the work directory is removed at the end unless --keep-work is given
# rerun: the same command; a run that was killed leaves its OUT directory and is started again from its beginning
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PK=$(cd "$HERE/../../s1b-handoff" && pwd)
LABEL=run; BENCH=; PROBE=; INPUT=; WORK=; OUT=; PSI=false; RESUME=false; THREADS=4; PROBE_ARGS=; KEEP=0
while [ $# -gt 0 ]; do
  case $1 in
    --label) LABEL=$2; shift 2 ;; --bench) BENCH=$2; shift 2 ;; --probe) PROBE=$2; shift 2 ;; --input) INPUT=$2; shift 2 ;; --work) WORK=$2; shift 2 ;; --out) OUT=$2; shift 2 ;;
    --psi) PSI=$2; shift 2 ;; --resume) RESUME=$2; shift 2 ;; --threads) THREADS=$2; shift 2 ;; --probe-args) PROBE_ARGS=$2; shift 2 ;; --keep-work) KEEP=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
for v in BENCH PROBE INPUT WORK OUT; do [ -n "${!v}" ] || { echo "--$(echo "$v" | tr A-Z a-z) is required" >&2; exit 2; }; done
mkdir -p "$OUT"; rm -rf "$WORK"; mkdir -p "$WORK"
{ echo "label=$LABEL"; echo "bench=$BENCH"; echo "input=$INPUT"; echo "psi=$PSI resume=$RESUME threads=$THREADS probe_args=$PROBE_ARGS"; env | grep -E '^DOTNET_(gc|GC)|^COMPlus_|^MALLOC_' | sort; echo "date=$(date -u +%FT%TZ)"; } > "$OUT/run.txt"
# shellcheck disable=SC2086
dotnet "$PROBE" --bench "$BENCH" --out "$OUT/gcprobe.series" $PROBE_ARGS -- sesa resume build --input "$INPUT" --work "$WORK" --threads "$THREADS" --psi "$PSI" --fsync true --resume "$RESUME" --keep false --hash false --markers true --label "$LABEL" > "$OUT/bench.out" 2> "$OUT/bench.err" &
PID=$!
python3 -I "$PK/s1b_sampler.py" --pid "$PID" --out "$OUT/independent.series" --summary "$OUT/independent.json" --interval-ms 100 --disk-interval-ms 5000 --dir "$WORK" > /dev/null 2>&1 &
S1=$!
python3 -I "$HERE/smaps_sampler.py" --pid "$PID" --anchor-file "$OUT/gcprobe.series.anchor" --out "$OUT/smaps.series" --interval-ms 100 > /dev/null 2>&1 &
S2=$!
wait "$PID"; RC=$?
wait "$S1" 2> /dev/null; wait "$S2" 2> /dev/null
echo "rc=$RC" >> "$OUT/run.txt"
[ "$KEEP" = 1 ] || rm -rf "$WORK"
grep -a 'rssanon\|total_s\|arena_peak\|GCPROBE' "$OUT/bench.out" "$OUT/bench.err" | sed 's/^[^:]*://' | head -20
exit "$RC"
