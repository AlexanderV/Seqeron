#!/usr/bin/env bash
# The package-end test policy of PROGRESS-S2.md ("Which set runs when"), in the order that the orchestrator's chain of S2.5 ran it, one stage at a time on an idle machine, with a progress log: the Python tests of this directory and
# check_deep_workflow.py, the Release build, the default set of SuffixTree.Esa.Tests and its skip accounting, SuffixTree.Persistent.Tests, SuffixTree.EmProto.Tests (the benchmark inputs must exist: gen_inputs.py), Category=Exhaustive,
# Category=Fuzz, the 10-minute differential harness (the seed of the day and a second seed), Category=Large once (the red tests of large_expected_red.txt are the only red ones expected), the checked build (-p:EsaBounds=true,
# ESA_EXPECT_BOUNDS=true) and its skip accounting. The invocations are those of .github/workflows/suffix-tree-deep.yml.
#   usage: run_package_end_policy.sh <out dir> [stage ...]    stages: python workflow build default persistent emproto exhaustive fuzz harness harness2 large checked (default: all, in this order)
#   environment: SEQERON_BENCH_DIR (default /tmp/stbench), HARNESS_SEED2 (the second seed, default the day's seed + 1), REPO (default: the repository of this script)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../.." && pwd)}
export SEQERON_BENCH_DIR=${SEQERON_BENCH_DIR:-/tmp/stbench}
OUT=${1:?out dir}; shift
STAGES=("$@"); [ ${#STAGES[@]} -eq 0 ] && STAGES=(python workflow build default persistent emproto exhaustive fuzz harness harness2 large checked)
mkdir -p "$OUT/trx" "$OUT/fuzz"
cd "$REPO" || exit 2
ESA=tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj
SKIPS=tests/SuffixTree/SuffixTree.Esa.Tests/skips.tsv
SEED=$(date -u +%Y%m%d)
SEED2=${HARNESS_SEED2:-$((SEED + 1))}
log() { echo "$(date -u +%H:%M:%S) $*" | tee -a "$OUT/progress.log"; }
log "chain start head $(git rev-parse --short=8 HEAD) stages ${STAGES[*]}"
for s in "${STAGES[@]}"; do
  log "S $s"
  case $s in
    python)     python3 -m unittest discover -s "$HERE" -p "test_*.py" > "$OUT/python.log" 2>&1; log "python rc=$?" ;;
    workflow)   python3 "$HERE/check_deep_workflow.py" > "$OUT/workflow.log" 2>&1; log "workflow rc=$?" ;;
    build)      dotnet build "$ESA" -c Release --nologo > "$OUT/build_release.log" 2>&1; log "build rc=$?" ;;
    default)    dotnet test "$ESA" -c Release --no-build --nologo --logger "trx;LogFileName=default.trx" --results-directory "$OUT/trx" > "$OUT/default.log" 2>&1; log "default rc=$?"
                python3 "$HERE/skip_accounting.py" --mode default --list "$SKIPS" --trx "$OUT/trx/default.trx" > "$OUT/skips_default.log" 2>&1; log "skips default rc=$?" ;;
    persistent) dotnet test tests/SuffixTree/SuffixTree.Persistent.Tests -c Release --nologo --logger "trx;LogFileName=persistent.trx" --results-directory "$OUT/trx" > "$OUT/persistent.log" 2>&1; log "persistent rc=$?" ;;
    emproto)    dotnet test tests/SuffixTree/SuffixTree.EmProto.Tests -c Release --nologo --logger "trx;LogFileName=emproto.trx" --results-directory "$OUT/trx" > "$OUT/emproto.log" 2>&1; log "emproto rc=$?" ;;
    exhaustive) dotnet test "$ESA" -c Release --no-build --nologo --filter "Category=Exhaustive" --logger "trx;LogFileName=exhaustive.trx" --results-directory "$OUT/trx" > "$OUT/exhaustive.log" 2>&1; log "exhaustive rc=$?" ;;
    fuzz)       dotnet test "$ESA" -c Release --no-build --nologo --filter "Category=Fuzz" --logger "trx;LogFileName=fuzz.trx" --results-directory "$OUT/trx" > "$OUT/fuzz.log" 2>&1; log "fuzz rc=$?" ;;
    harness)    ESA_FUZZ_SEED=$SEED ESA_FUZZ_BUDGET_S=600 ESA_FUZZ_HANG_S=900 ESA_FUZZ_REPORT="$OUT/fuzz/report.txt" ESA_FUZZ_JOURNAL="$OUT/fuzz/journal" \
                dotnet test "$ESA" -c Release --no-build --nologo --filter "FullyQualifiedName~FullDifferentialFuzzTests" --logger "trx;LogFileName=harness.trx" --results-directory "$OUT/trx" > "$OUT/harness.log" 2>&1; log "harness seed $SEED rc=$?" ;;
    harness2)   ESA_FUZZ_SEED=$SEED2 ESA_FUZZ_BUDGET_S=600 ESA_FUZZ_HANG_S=900 ESA_FUZZ_REPORT="$OUT/fuzz/report2.txt" ESA_FUZZ_JOURNAL="$OUT/fuzz/journal2" \
                dotnet test "$ESA" -c Release --no-build --nologo --filter "FullyQualifiedName~FullDifferentialFuzzTests" --logger "trx;LogFileName=harness2.trx" --results-directory "$OUT/trx" > "$OUT/harness2.log" 2>&1; log "harness seed $SEED2 rc=$?" ;;
    large)      dotnet test "$ESA" -c Release --no-build --nologo --filter "Category=Large" --logger "trx;LogFileName=large.trx" --results-directory "$OUT/trx" > "$OUT/large.log" 2>&1; log "large rc=$?"
                python3 "$HERE/trx_summary.py" --title "Large" --expected-red "$HERE/large_expected_red.txt" --grep LARGE-REPORT "$OUT/trx/large.trx" > "$OUT/large_summary.md" 2>&1; log "large summary rc=$?" ;;
    checked)    dotnet build "$ESA" -c Release --nologo -p:EsaBounds=true > "$OUT/build_checked.log" 2>&1; log "build checked rc=$?"
                ESA_EXPECT_BOUNDS=true dotnet test "$ESA" -c Release --no-build --nologo --logger "trx;LogFileName=checked.trx" --results-directory "$OUT/trx" > "$OUT/checked.log" 2>&1; log "checked rc=$?"
                python3 "$HERE/skip_accounting.py" --mode checked --list "$SKIPS" --trx "$OUT/trx/checked.trx" > "$OUT/skips_checked.log" 2>&1; log "skips checked rc=$?" ;;
    *) log "unknown stage $s" ;;
  esac
done
log "ALLDONE"
