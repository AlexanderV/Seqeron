#!/usr/bin/env bash
# S2.15 gate rows G3.1 and G3.2 (PROGRESS-S2.md, "S2.15 pre-registered gate rows"): the Structure level of the reader on a container: the whole structure (LCP, child table, statistics, text SHA-256) re-derived in one pass.
# What it measures: `SuffixTree.Esa.Bench sesa handoff open --level structure --access checked --sha true` on the container: the result (ok = exit code 0), the seconds of the pass, the RssAnon peak of the pass (20 ms sampler);
# the scratch of the pass goes to the work directory, which is emptied before and removed after.
# usage: g3_structure.sh <container> <label> <rows file> [<work dir>]      prints the rows; exit code = the exit code of the Bench (0 ok, 3 corrupt, 4 not applicable, 5 error)
# environment: S215_DIR (default /tmp/stbench/s215), as common.sh
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
C=${1:?container}; LABEL=${2:?label}; ROWS=${3:?rows file}; WORK=${4:-$S/g3_work}
rm -rf "$WORK"; mkdir -p "$WORK"
dotnet "$BENCH_NEW/SuffixTree.Esa.Bench.dll" sesa handoff open --container "$C" --level structure --access checked --sha true --work "$WORK" --label "$LABEL" > "$ROWS" 2>&1
rc=$?
rm -rf "$WORK"
echo "structure rc=$rc head $(head_label)" >> "$ROWS"
grep -E "open_n|open_result|open_seconds|open_structure_s|open_rssanon_peak_mb|open_rssanon_before|structure rc" "$ROWS" | cut -f3-6 | cut -c1-200
exit $rc
