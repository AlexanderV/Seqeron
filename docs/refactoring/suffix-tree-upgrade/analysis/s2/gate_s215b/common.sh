#!/usr/bin/env bash
# S2.15b (PROGRESS-S2.md, "S2.15b pre-registered rows"): the settings that every script of this directory shares. Source it; nothing here runs a job.
#   S215B_DIR   the scratch area of the package (worktrees, builds, containers, pattern files); default /tmp/stbench/s215b. Never inside the repository.
#   SEQERON_BENCH_DIR   the benchmark inputs (data/), default /tmp/stbench.   RESULTS_DIR   where the result files go (results_s215b_*), default analysis/bench of this repository.
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
unset DOTNET_GCHeapHardLimit
GATE_SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"            # analysis/s2/gate_s215b
ANALYSIS="$(cd "$GATE_SRC/../.." && pwd)"                            # analysis
ROOT="$(cd "$ANALYSIS/../../../.." && pwd)"                          # repository root
S=${S215B_DIR:-/tmp/stbench/s215b}
D=${SEQERON_BENCH_DIR:-/tmp/stbench}
RESULTS_DIR=${RESULTS_DIR:-$ANALYSIS/bench}
LIBSAIS_BIN=${LIBSAIS_BIN:-$D/b9/sa_bench_libsais}               # the drift control (analysis/bench/run_1b9_gate.sh builds it)
ABAPP=$S/abapp; CONT=$S/cont; PAT=$S/pat
S1HEAD=56456a72
# the heads of the list of the package, in the order of the history: label commit
HEADS="s1:56456a72 s23:0bfb2114 s24:bf7eb2a0 s25:2ccfd03e s26:dea6d81c s27:74ff8e39 s28:ccf305ad s29:7b69bf8a s214:72c4b31c s214b:00bc1490 s211:876f1a95 s212:fadd05d4 s212b:b602cfd1 s212c:5a05cf6b fin:fd797920"
mkdir -p "$S"
esa_dir() { echo "$S/esa_$1"; }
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
drift() {
  # the cumulative steal time of all CPUs (the 8th value of the cpu line of /proc/stat, in 1/100 s; the hypervisor took that much from the container) is written at every control: its difference over a session is the steal of the session
  printf '%s\t%s\tsteal_jiffies\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$1" "$(awk '/^cpu /{print $9}' /proc/stat)" >> "$RESULTS_DIR/results_s215b_steal.tsv"
  DRIFT_OUT="$RESULTS_DIR/results_s215b_drift.tsv" LIBSAIS_BIN="$LIBSAIS_BIN" D="$D" "$ANALYSIS/bench/drift_s25b.sh" "$1"
}
# the host that a session ran on (the CPU model number differs between the machines that the container gets: the model, the stepping, the L3 and the clock are written beside every session)
host_line() { echo "host $(lscpu | awk -F: '/Model:/{m=$2} /Stepping/{s=$2} /L3 cache/{c=$2} /Model name/{n=$2} END{gsub(/^ +/,"",m); gsub(/^ +/,"",s); gsub(/^ +/,"",c); gsub(/^ +/,"",n); printf "model %s stepping %s L3 %s name %s", m, s, c, n}') kernel $(uname -r) runtime $(ls /root/.dotnet/shared/Microsoft.NETCore.App) $(date -u +%Y-%m-%dT%H:%M:%SZ)"; }
