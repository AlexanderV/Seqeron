#!/bin/bash
# S2.16b measurement script (row B7), outside src/ and apps/: the builder alone at 5.2 x 10^8 symbols of genome-like text (Core, four threads) with the runtime's generation 0 budget varied THROUGH THE ENVIRONMENT OF THE MEASUREMENT
# (DOTNET_GCgen0size, hexadecimal as the runtime reads it; DOTNET_GCgen0MaxBudget on request), for the head (A) and for the change (B): one build per cell, both samplers, a row per build in the table. This is a measurement of the product
# on hosts whose collector keeps a small or a large budget (the owner's Mac has another last-level cache than this box), not a setting of it: nothing here is shipped and no file of the product reads these variables.
#   usage: host_budget.sh --data DIR --table FILE --bench-a DLL --bench-b DLL [--n 520000000] [--budgets "0x1000000 0x4000000 0x10000000"] [--also-max-budget] [--only A|B]
#   a cell: label "<A|B>-gen0size-<hex>" (or "-unset", "-maxbudget-<hex>"); the table is the one of grid.sh (the column `env` says which variable was set)
# rerun: the same command; a cell that is already in the table is skipped
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
DATA=; TABLE=; BA=; BB=; N=520000000; BUDGETS="0x1000000 0x4000000 0x10000000"; MAXB=0; ONLY=
while [ $# -gt 0 ]; do
  case $1 in
    --data) DATA=$2; shift 2 ;; --table) TABLE=$2; shift 2 ;; --bench-a) BA=$2; shift 2 ;; --bench-b) BB=$2; shift 2 ;; --n) N=$2; shift 2 ;; --budgets) BUDGETS=$2; shift 2 ;; --also-max-budget) MAXB=1; shift ;; --only) ONLY=$2; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
cell() { # head bench tag env
  local head=$1 bench=$2 tag=$3 envs=$4
  if [ -f "$TABLE" ] && awk -F'\t' -v h="$head" -v t="$tag" '$1 == h && $6 == t { found = 1 } END { exit !found }' "$TABLE"; then echo "skip $head $tag (in the table)"; return; fi
  "$HERE/grid.sh" --bench "$bench" --data "$DATA" --kind genome --n "$N" --profile core --resume off --tag "$tag" --hash no --head "$head" --table "$TABLE" ${envs:+--env "$envs"}
}
for head in A B; do
  [ -n "$ONLY" ] && [ "$ONLY" != "$head" ] && continue
  bench=$BA; [ "$head" = B ] && bench=$BB
  cell "$head" "$bench" "h-unset" ""
  for b in $BUDGETS; do
    cell "$head" "$bench" "h-gen0size-$b" "DOTNET_GCgen0size=$b"
    [ "$MAXB" = 1 ] && cell "$head" "$bench" "h-maxbudget-$b" "DOTNET_GCgen0MaxBudget=$b"
  done
done
