#!/usr/bin/env bash
# The Structure-level rows of work package S2.8: `sesa handoff open --level structure` of one container, alternating the S1 build (arm base), the S1 build again (the null of the instrument) and the build of the head (arm new), `reps` rounds, one fresh process per figure; the scratch of the
# head goes to $WORK and its size is sampled every 2 s (the peak of the work directory is the gate "scratch <= 12 B/char"; the Bench also prints the peak that the pass counted itself). Run on an idle machine (the rows are times).
#   usage: run_s28_structure.sh <container> <out.tsv> [reps] [arms]        arms: any of base base2 new (default: base base2 new)
#   environment: BASE (the Bench of the S1 head with s25b_base_container.patch, default /tmp/stbench/s25/bin_base_c), NEW (the Bench of the head, default /tmp/stbench/s28/bin_new), WORK (the scratch directory of the head, default /tmp/stbench/s28/work_s)
set -u
export PATH="$PATH:/root/.dotnet" DOTNET_ROOT=/root/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=${SEQERON_BENCH_DIR:-/tmp/stbench}
C=${1:?container}; OUT=${2:?out.tsv}; REPS=${3:-5}; ARMS=${4:-"base base2 new"}
BASE=${BASE:-/tmp/stbench/s25/bin_base_c}; NEW=${NEW:-/tmp/stbench/s28/bin_new}; WORK=${WORK:-/tmp/stbench/s28/work_s}
mkdir -p "$WORK"; : > "$OUT"
printf 'round\tarm\tstructure_s\twall_s\trssanon_peak_mb\tscratch_peak_bytes\twork_dir_peak_bytes\tresult\n' >> "$OUT"
for ((r = 1; r <= REPS; r++)); do
  for arm in $ARMS; do
    bin=$BASE; [ "$arm" = new ] && bin=$NEW
    peak=0; sampler=
    if [ "$arm" = new ]; then
      ( while true; do s=$(du -sb "$WORK" 2>/dev/null | cut -f1); [ "${s:-0}" -gt "$peak" ] && peak=$s && echo "$peak" > "$WORK.peak"; sleep 2; done ) & sampler=$!
      echo 0 > "$WORK.peak"
    fi
    t0=$(date +%s.%N)
    if [ "$arm" = new ]; then txt=$(cd "$bin" && dotnet SuffixTree.Esa.Bench.dll sesa handoff open --container "$C" --level structure --work "$WORK" --label "$arm" 2>&1)
    else txt=$(cd "$bin" && dotnet SuffixTree.Esa.Bench.dll sesa handoff open --container "$C" --level structure --label "$arm" 2>&1); fi
    t1=$(date +%s.%N)
    [ -n "$sampler" ] && kill "$sampler" 2>/dev/null && wait "$sampler" 2>/dev/null
    get() { echo "$txt" | awk -F'\t' -v m="$1" '$3 == m { print $4; exit }'; }
    wp=0; [ "$arm" = new ] && wp=$(cat "$WORK.peak" 2>/dev/null || echo 0)
    printf '%s\t%s\t%s\t%.2f\t%s\t%s\t%s\t%s\n' "$r" "$arm" "$(get open_structure_s)" "$(echo "$t1 - $t0" | bc)" "$(get open_rssanon_peak_mb)" "$(get open_structure_scratch_peak_bytes)" "$wp" "$(get open_result)" >> "$OUT"
  done
done
python3 - "$OUT" <<'PY'
import statistics, sys
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
arms = {}
for r in rows:
    try: arms.setdefault(r[1], []).append(float(r[2]))
    except ValueError: pass
for a, v in arms.items(): print(f'{a}: median {statistics.median(v):.3f} s  min {min(v):.3f}  max {max(v):.3f}  ({len(v)} runs)')
if 'base' in arms and 'new' in arms: print(f'new / base (median): {statistics.median(arms["new"]) / statistics.median(arms["base"]):.3f}' + (f'   null (base2 / base): {statistics.median(arms["base2"]) / statistics.median(arms["base"]):.3f}' if 'base2' in arms else ''))
PY
