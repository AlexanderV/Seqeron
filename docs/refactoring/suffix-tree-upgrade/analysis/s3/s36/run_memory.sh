#!/usr/bin/env bash
# ST-S3 work package S3.6, row R5: RssAnon of the build of a collection container, of opening it at the Structure level and of 10^6 document queries, in a PLAIN process (the probe, not a test host), 3 fresh processes per cell.
# Needs SEQERON_BENCH_DIR (data/dna_100m.txt, data/dna_1000m.txt), the probe built, S36_WORK on a disk with room (a 5 x 10^8 cell needs about 13 GB: the container 6.6 GB, its scratch, the FASTA file).
#   usage: run_memory.sh <results dir> <n> <r> [processes (default 3)] [level (default Structure)]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
OUT=${1:?results dir}; N=${2:?symbols}; R=${3:?records}; P=${4:-3}; LEVEL=${5:-Structure}
PROBE=${S36_PROBE_DIR:-$SEQERON_BENCH_DIR/s36probe}
mkdir -p "$OUT"
for p in $(seq 1 "$P"); do
  f="$OUT/memory_n${N}_r${R}_p${p}.txt"
  [ -s "$f" ] && grep -q S36-MEM-VERDICT "$f" && { echo "skip $f"; continue; }
  dotnet build-server shutdown > /dev/null 2>&1
  echo "$(date -u +%FT%TZ) memory n=$N r=$R process $p start load $(cut -d' ' -f1 /proc/loadavg) free_gb $(df -BG --output=avail / | tail -1 | tr -d ' G')" | tee -a "$OUT/memory_progress.log"
  dotnet "$PROBE/S36Probe.dll" memory --n "$N" --r "$R" --level "$LEVEL" > "$f" 2>&1
  echo "$(date -u +%FT%TZ) memory n=$N r=$R process $p rc=$?" | tee -a "$OUT/memory_progress.log"
  sed -i "s#${SEQERON_BENCH_DIR:-no-bench-dir}#\$SEQERON_BENCH_DIR#g; s#$HOME#<home>#g" "$f"
  grep -h "S36-MEM" "$f"
done
