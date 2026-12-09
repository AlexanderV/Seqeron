#!/usr/bin/env bash
# The mutant audit of work package S2.12c: the mutants of make_s212c_mutants.py (all, or the ids of an ids file) in three worktrees at <commit>, the ids dealt round-robin, run_s25b_mutants.py in each (stage 1: the test classes of the package that own the mutated code,
# stage 2: the whole namespace of the package (the corpus builds included), stage 3: the tests of the text path that share the builder), the three result files joined.
#   usage: run_s212c_mutants.sh <commit> <result.tsv> [ids file]
#   environment: MUTANT_FAILFAST (default 1: a test run stops at its first failing test, which is the kill; 0 runs every selected test), W (the scratch directory with the worktrees wt_m1 .. wt_m3, default /tmp/stbench/s212c/mut), REPO (default: the repository of this script)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=${SEQERON_BENCH_DIR:-/tmp/stbench}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
W=${W:-/tmp/stbench/s212c/mut}
commit=${1:?commit}; out=${2:?result.tsv}; ids=${3:-}
mkdir -p "$W"
python3 "$HERE/make_s212c_mutants.py" "$REPO" "$W/s212c_listed.json" | tail -1
if [ -z "$ids" ]; then ids=$W/ids_all.txt; python3 -c "import json,sys; print('\n'.join(m['id'] for m in json.load(open('$W/s212c_listed.json'))))" > "$ids"; fi
python3 - "$ids" "$W" <<'PY'
import sys
ids = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
for k in range(3):
    open(f'{sys.argv[2]}/ids_slice{k + 1}.txt', 'w').write('\n'.join(ids[k::3]) + '\n')
PY
for k in 1 2 3; do
  [ -d "$W/wt_m$k" ] || git -C "$REPO" worktree add --detach "$W/wt_m$k" "$commit" > /dev/null
  git -C "$W/wt_m$k" checkout -q --detach "$commit" && git -C "$W/wt_m$k" status --short | head -3
done
pids=()
for k in 1 2 3; do
  ( MUTANT_IDS=$W/ids_slice$k.txt MUTANT_FAILFAST=${MUTANT_FAILFAST:-1} MUTANT_STAGE2_LIMIT=${MUTANT_STAGE2_LIMIT:-2400} MUTANT_LARGE_LIMIT=${MUTANT_LARGE_LIMIT:-1800} MUTANT_TEST_LIMIT=${MUTANT_TEST_LIMIT:-600} MUTANT_BUILD_LIMIT=${MUTANT_BUILD_LIMIT:-600} \
      python3 "$HERE/run_s25b_mutants.py" "$W/wt_m$k" "$W/s212c_listed.json" "$W/result_m$k.tsv" > "$W/log_m$k.txt" 2>&1 ) &
  pids+=($!)
done
wait "${pids[@]}"
cat "$W"/result_m1.tsv "$W"/result_m2.tsv "$W"/result_m3.tsv > "$out"
echo "done: $(wc -l < "$out") mutants judged"
