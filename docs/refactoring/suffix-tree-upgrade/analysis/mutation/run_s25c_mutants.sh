#!/usr/bin/env bash
# The mutant audit of work package S2.5c: the ids of an ids file (default: the 49 survivors and the 65 mutants not run of S2.5b) in three worktrees at <commit>, the ids dealt round-robin, run_s25b_mutants.py in each (stage 1: the owning classes and the
# classes that S2.5c added, stage 2: the default-set classes of the navigation side with a limit that fits a loaded machine, stage 3: the Large tests over the generated sections and the sparse shells), the three result files joined.
#   usage: run_s25c_mutants.sh <commit> <result.tsv> [ids file]
#   environment: W (the scratch directory with the worktrees wt_m1 .. wt_m3, default /tmp/stbench/s25c), REPO (default: the repository of this script)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
W=${W:-/tmp/stbench/s25c}
commit=${1:?commit}; out=${2:?result.tsv}; ids=${3:-}
if [ -z "$ids" ]; then ids=$W/ids_all.txt; cat "$HERE/s25b_ids_survivors.txt" "$HERE/s25b_ids_notrun.txt" | grep -v '^#' | grep -v '^$' > "$ids"; fi
python3 "$HERE/make_s25_mutants.py" "$REPO" "$W/s25_listed.json" | tail -1
python3 - "$ids" "$W" <<'PY'
import sys
ids = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
for k in range(3):
    open(f'{sys.argv[2]}/ids_slice{k + 1}.txt', 'w').write('\n'.join(ids[k::3]) + '\n')
PY
pids=()
for k in 1 2 3; do
  git -C "$W/wt_m$k" checkout -q --detach "$commit" && git -C "$W/wt_m$k" status --short | head -3
  ( MUTANT_IDS=$W/ids_slice$k.txt MUTANT_STAGE2_LIMIT=${MUTANT_STAGE2_LIMIT:-2400} MUTANT_LARGE_LIMIT=${MUTANT_LARGE_LIMIT:-1800} MUTANT_TEST_LIMIT=${MUTANT_TEST_LIMIT:-420} MUTANT_BUILD_LIMIT=${MUTANT_BUILD_LIMIT:-600} \
      python3 "$HERE/run_s25b_mutants.py" "$W/wt_m$k" "$W/s25_listed.json" "$W/result_m$k.tsv" > "$W/log_m$k.txt" 2>&1 ) &
  pids+=($!)
done
wait "${pids[@]}"
cat "$W"/result_m1.tsv "$W"/result_m2.tsv "$W"/result_m3.tsv > "$out"
echo "done: $(wc -l < "$out") mutants judged"
