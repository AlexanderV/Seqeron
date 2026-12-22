#!/usr/bin/env bash
# S2.15 gate: makes the builds that the rows need from two detached worktrees (nothing is measured here). Rerun after a container reset:
#   setup_builds.sh [<head commit, default HEAD at the first run: fd797920>] [<S1 head, default 56456a72>]
# Produces under $S215_DIR (default /tmp/stbench/s215): wt_new, wt_s1 (the worktrees), bin_new_bench / bin_s1_bench (SuffixTree.Esa.Bench), esa_new / esa_s1 (SuffixTree.Esa.dll and its dependencies),
# gate_new / gate_s1 (analysis/bench/gate1b9 against each: the in-memory build of the S1 gate), abapp (the in-process A/B client), querygate (QueryGate against the head), the C programs g2_sa_check and g2_oracle,
# and crc32c_ref (the independent CRC-32C of analysis/em). libsais must exist built at $LIBSAIS_SRC (see analysis/bench/run_1b9_gate.sh for its commit and options).
set -eu
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
NEW=${1:-fd797920}; S1HEAD=${2:-56456a72}
cd "$ROOT"
[ -d "$S/wt_new" ] || git worktree add --detach "$S/wt_new" "$NEW"
[ -d "$S/wt_s1" ] || git worktree add --detach "$S/wt_s1" "$S1HEAD"
P="-c Release -p:NuGetAudit=false"
for w in new s1; do
  ( cd "$S/wt_$w" && dotnet build apps/SuffixTree.Esa.Bench/SuffixTree.Esa.Bench.csproj $P -o "$S/bin_${w}_bench" > "$S/build_bench_$w.log" 2>&1 \
    && dotnet build src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj $P -o "$S/esa_$w" > "$S/build_esa_$w.log" 2>&1 )
  dotnet build "$ANALYSIS/bench/gate1b9/Gate1b9.csproj" $P -p:EsaDir="$S/esa_$w" -o "$S/gate_$w" > "$S/build_gate_$w.log" 2>&1
done
dotnet build "$ANALYSIS/bench/abapp/abapp.csproj" $P -o "$S/abapp" > "$S/build_abapp.log" 2>&1
dotnet build "$GATE_SRC/QueryGate/QueryGate.csproj" $P -p:EsaDir="$S/esa_new" -o "$S/querygate" > "$S/build_querygate.log" 2>&1
gcc -O3 -Wno-deprecated-declarations -I "$LIBSAIS_SRC/include" "$GATE_SRC/g2_sa_check.c" "$LIBSAIS_SRC/build/liblibsais.a" -fopenmp -lcrypto -o "$S/g2_sa_check"
gcc -O3 -I "$LIBSAIS_SRC/include" "$GATE_SRC/g2_oracle.c" "$LIBSAIS_SRC/build/liblibsais.a" -fopenmp -o "$S/g2_oracle"
gcc -O3 "$ANALYSIS/em/crc32c_ref.c" -o "$S/crc32c_ref"
echo "builds ready in $S; head $(git -C "$S/wt_new" rev-parse --short=8 HEAD), S1 head $(git -C "$S/wt_s1" rev-parse --short=8 HEAD)"
