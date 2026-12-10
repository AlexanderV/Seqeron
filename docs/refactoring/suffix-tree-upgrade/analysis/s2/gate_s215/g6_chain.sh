#!/usr/bin/env bash
# S2.15 gate row G6.1 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the full run of all categories, ONCE, on the final head: zero red expected; a red is a finding.
# What it runs, one stage at a time on an idle machine, in this order (the stages of analysis/ci/run_package_end_policy.sh with every stage, and the rest of the brief):
#   python workflow build default persistent emproto exhaustive fuzz harness harness2 large      (the policy script; `harness` seed = the UTC date, `harness2` = the next date; Large once)
#   vectors     Category=Vectors of SuffixTree.Esa.Tests (SEQERON_BENCH_DIR; after gen_inputs.py if the inputs are missing)
#   other       SuffixTree.Tests and SuffixTree.Mcp.Core.Tests (Release)
#   apps        Release builds, no incremental, of apps/SuffixTree.Esa.Bench and apps/SuffixTree.EmProto: 0 warnings, 0 errors
#   checked     the checked build (-p:EsaBounds=true, ESA_EXPECT_BOUNDS=true) and its skip accounting (last: it writes the same bin/Release as the default build)
# Then the summary (<out dir>/summary.txt): one line per stage with the counts of the test runs, the duration, and the verdict "zero red" or the failed tests by name.
# usage: g6_chain.sh <out dir> [stage ...]      (default: all stages in the order above; a chain that a restart killed is rerun from the start of the stage that it killed: name the stages)
# environment: SEQERON_BENCH_DIR (default /tmp/stbench). Needs 15 GB of free disk for the Large category and about 3.5 hours.
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
OUT=${1:?out dir}; shift; mkdir -p "$OUT"
STAGES=("$@"); [ ${#STAGES[@]} -eq 0 ] && STAGES=(python workflow build default persistent emproto exhaustive fuzz harness harness2 large vectors other apps checked)
POLICY=$ANALYSIS/ci/run_package_end_policy.sh
ESA=tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj
export SEQERON_BENCH_DIR=$D
log() { echo "$(date -u +%H:%M:%S) $*" | tee -a "$OUT/g6_progress.log"; }
cd "$ROOT" || exit 2
log "G6 head $(git rev-parse --short=8 HEAD) stages ${STAGES[*]}"
for s in "${STAGES[@]}"; do
  log "stage $s"
  case $s in
    python|workflow|build|default|persistent|emproto|exhaustive|fuzz|harness|harness2|large|checked) bash "$POLICY" "$OUT" "$s" > "$OUT/policy_$s.out" 2>&1; log "stage $s rc=$?" ;;
    vectors) [ -f "$D/data/dna_10m.txt" ] || python3 "$ANALYSIS/bench/gen/gen_inputs.py" "$D"
             dotnet test "$ESA" -c Release --no-build --nologo --filter "Category=Vectors" --logger "trx;LogFileName=vectors.trx" --results-directory "$OUT/trx" > "$OUT/vectors.log" 2>&1; log "vectors rc=$?" ;;
    other)   for p in SuffixTree.Tests SuffixTree.Mcp.Core.Tests; do
               dotnet test "tests/SuffixTree/$p/$p.csproj" -c Release --nologo --logger "trx;LogFileName=$p.trx" --results-directory "$OUT/trx" > "$OUT/$p.log" 2>&1; log "$p rc=$?"
             done ;;
    apps)    for a in SuffixTree.Esa.Bench SuffixTree.EmProto; do
               dotnet build "apps/$a/$a.csproj" -c Release --no-incremental --nologo > "$OUT/build_$a.log" 2>&1; log "build $a rc=$? $(grep -E '^ +[0-9]+ (Warning|Error)\(s\)' "$OUT/build_$a.log" | tr -s ' ' | tr '\n' ' ')"
             done ;;
    *) log "unknown stage $s" ;;
  esac
done
{
  echo "G6 summary, head $(git rev-parse --short=8 HEAD), $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  grep -E " rc=" "$OUT/progress.log" 2>/dev/null | sed 's/^/policy: /'
  for f in default persistent emproto exhaustive fuzz harness harness2 large checked vectors SuffixTree.Tests SuffixTree.Mcp.Core.Tests; do
    [ -f "$OUT/$f.log" ] && echo "$f: $(grep -E '^(Passed|Failed)!' "$OUT/$f.log" | tail -1 | tr -s ' ') | build $(grep -E '^ +[0-9]+ Warning\(s\)' "$OUT/build_release.log" 2>/dev/null | tail -1 | tr -s ' ')"
  done
  for t in "$OUT"/trx/*.trx; do [ -f "$t" ] && echo "red in $(basename "$t"): $(grep -o 'outcome="Failed"' "$t" | wc -l) failed results"; done
  [ -f "$OUT/fuzz/report.txt" ] && { echo "harness report (seed 1):"; grep -E "cases|failure|seed" "$OUT/fuzz/report.txt" | head -8; }
  [ -f "$OUT/fuzz/report2.txt" ] && { echo "harness report (seed 2):"; grep -E "cases|failure|seed" "$OUT/fuzz/report2.txt" | head -8; }
  for f in skips_default skips_checked python workflow large_summary; do [ -f "$OUT/$f.log" ] && echo "$f: $(tail -2 "$OUT/$f.log" | tr '\n' ' ' | cut -c1-300)"; [ -f "$OUT/$f.md" ] && echo "$f: $(head -5 "$OUT/$f.md" | tr '\n' ' ' | cut -c1-300)"; done
} > "$OUT/summary.txt" 2>&1
cat "$OUT/summary.txt"
