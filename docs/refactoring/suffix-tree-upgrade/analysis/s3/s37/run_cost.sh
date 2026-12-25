#!/usr/bin/env bash
# ST-S3 work package S3.7, rows R3, R4 and R18: one cell of the plain probe (analysis/s3/s37/probe) in fresh processes, a result file per process (a finished file is skipped, so that the run resumes after a restart of the machine).
#   modes: list (listing per occurrence, row R3), memory (the colour-counting pass per symbol and RssAnon beyond the open index: rows R4 (a) and (b)), kcommon (the k-common pass alone: row R4 (d)); the first runs of the memory cells also timed the k-common pass in the same process after the counting pass, with the counts of the instance still held: those S37-KCOMMON lines of the memory_ files are superseded by the kcommon_ files, walk (the MEM walk of the collection against the member of the strand layer: row R18)
#   usage: run_cost.sh <results dir> <list|memory|kcommon|walk> <n> <r> [processes (default 3)]
# Needs SEQERON_BENCH_DIR with data/dna_10m.txt, dna_100m.txt, the probe built (build_probe.sh), S36_WORK on a disk with room, and nothing else of the machine running beside it.
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
OUT=${1:?results dir}; MODE=${2:?list|memory|walk}; N=${3:?letters}; R=${4:?records}; P=${5:-3}
PROBE=${S37_PROBE_DIR:-$SEQERON_BENCH_DIR/s37probe}
mkdir -p "$OUT"
for p in $(seq 1 "$P"); do
  f="$OUT/${MODE}_n${N}_r${R}_p${p}.txt"
  [ -s "$f" ] && grep -q VERDICT "$f" && { echo "skip $f"; continue; }
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) $MODE n=$N r=$R process $p start load $(cut -d' ' -f1 /proc/loadavg) free_gb $(df -BG --output=avail / | tail -1 | tr -d ' G')" | tee -a "$OUT/progress.log"
  dotnet "$PROBE/S37Probe.dll" "$MODE" --n "$N" --r "$R" > "$f" 2>&1
  echo "$(date -u +%FT%TZ) $MODE n=$N r=$R process $p rc=$?" | tee -a "$OUT/progress.log"
  sed -i "s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$f"
  grep -h "S37-" "$f" | grep -v INPUT
done
