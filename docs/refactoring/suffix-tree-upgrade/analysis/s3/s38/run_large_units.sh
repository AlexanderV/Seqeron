#!/usr/bin/env bash
# ST-S3 work package S3.8, row R11: the Category=Large stage in resumable units, one test process for each test method of a class with [Category("Large")] (the list is large_units.txt, made from the list of the previous package and checked against the classes
# that carry the category by `grep -rl 'Category("Large")'`). A unit that has a result file is skipped; several runners may run: a unit is claimed by making its directory. The filter is FullyQualifiedName alone (the adapter's filter
# `Category=Large&FullyQualifiedName~X` selects nothing), and the executed count of each unit is read from its trx.
#   usage: run_large_units.sh <out dir> <units file> [runner name]
set -u
export PATH="$PATH:${DOTNET_ROOT:-$HOME/.dotnet}" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 DOTNET_gcServer=0
OUT=${1:?out dir}; UNITS=${2:?units file}; NAME=${3:-r1}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${REPO:-$(cd "$HERE/../../../../../.." && pwd)}
ESA=$REPO/tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj
mkdir -p "$OUT/claims" "$OUT/units"
while read -r unit; do
  [ -z "$unit" ] && continue
  key=$(echo "$unit" | tr './' '__')
  [ -s "$OUT/units/$key.tsv" ] && continue
  mkdir "$OUT/claims/$key" 2> /dev/null || continue
  echo "$(date -u +%T) start $unit ($NAME)" >> "$OUT/progress.log"
  dotnet test "$ESA" -c Release --no-build --no-restore --nologo --filter "FullyQualifiedName~$unit" --logger "trx;LogFileName=$key.trx" --results-directory "$OUT/trx" > "$OUT/units/$key.log" 2>&1
  rc=$?
  read -r executed passed failed <<< "$(python3 - "$OUT/trx/$key.trx" << 'PY'
import re, sys
try:
    s = open(sys.argv[1]).read()
    m = re.search(r'<Counters ([^>]*)>', s)
    a = dict(re.findall(r'(\w+)="(\d+)"', m.group(1))) if m else None
    print(a['executed'], a['passed'], int(a['error']) + int(a['failed'])) if a else print(0, 0, 0)
except OSError:
    print(0, 0, 0)
PY
)"
  printf '%s\t%s\t%s\t%s\t%s\n' "$unit" "$executed" "$passed" "$failed" "$rc" > "$OUT/units/$key.tsv"
  echo "$(date -u +%T) done rc=$rc executed=$executed passed=$passed failed=$failed $unit" >> "$OUT/progress.log"
done < "$UNITS"
