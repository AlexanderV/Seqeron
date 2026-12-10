#!/usr/bin/env bash
# S2.15 gate (docs/refactoring/suffix-tree-upgrade/PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the settings that every script of this directory shares. Source it; nothing here runs a job.
#   S215_DIR   the scratch area of the gate (binaries, work directories, query files); default /tmp/stbench/s215. Never inside the repository.
#   SEQERON_BENCH_DIR   the benchmark inputs (data/, queries/); default /tmp/stbench.
#   RESULTS_DIR   where the result files go (results_s215_*); default analysis/bench of this repository.
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
unset DOTNET_GCHeapHardLimit
GATE_SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"            # analysis/s2/gate_s215
ANALYSIS="$(cd "$GATE_SRC/../.." && pwd)"                            # analysis
ROOT="$(cd "$ANALYSIS/../../../.." && pwd)"                          # repository root
S=${S215_DIR:-/tmp/stbench/s215}
D=${SEQERON_BENCH_DIR:-/tmp/stbench}
RESULTS_DIR=${RESULTS_DIR:-$ANALYSIS/bench}
BENCH_NEW=$S/bin_new_bench; BENCH_S1=$S/bin_s1_bench      # SuffixTree.Esa.Bench of the head under test / of the S1 head
ESA_NEW=$S/esa_new; ESA_S1=$S/esa_s1                       # SuffixTree.Esa.dll and its dependencies (abapp, QueryGate, gate1b9)
GATE_NEW=$S/gate_new; GATE_S1=$S/gate_s1                   # analysis/bench/gate1b9 compiled against each
ABAPP=$S/abapp; QUERYGATE=$S/querygate
LIBSAIS_SRC=${LIBSAIS_SRC:-/tmp/stbench/libsais_src}       # libsais 2.9.1 at 1aae6344b8a58f00626f001b1fe33bdbecd5e469, built: build/liblibsais.a
LIBSAIS_BIN=${LIBSAIS_BIN:-$D/b9/sa_bench_libsais}         # the drift control (analysis/bench/run_1b9_gate.sh builds it)
mkdir -p "$S"
head_label() { git -C "$ROOT" rev-parse --short=8 HEAD; }
# the condition of every timed row: the build server down, the one-minute load average below 0.3 (waits up to 5 minutes, then goes on and says so)
quiet() {
  dotnet build-server shutdown > /dev/null 2>&1
  local t=$(date +%s) l
  while :; do
    l=$(cut -d' ' -f1 /proc/loadavg)
    if awk -v l="$l" 'BEGIN{exit !(l < 0.30)}'; then break; fi
    if [ $(( $(date +%s) - t )) -gt 300 ]; then echo "WARNING: load $l after 300 s, going on" >&2; break; fi
    sleep 5
  done
  echo "load $(cut -d' ' -f1-3 /proc/loadavg) at $(date -u +%H:%M:%SZ)"
}
# one row of the machine drift control (analysis/bench/drift_s25b.sh: libsais of dna_10m, 5 processes, S1 reference 0.328 s)
drift() { DRIFT_OUT="$RESULTS_DIR/results_s215_drift.tsv" LIBSAIS_BIN="$LIBSAIS_BIN" D="$D" "$ANALYSIS/bench/drift_s25b.sh" "$1"; }
