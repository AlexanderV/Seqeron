#!/usr/bin/env bash
# S2.15b: makes the builds that the bisection needs (nothing is measured here). Rerun after a container reset; what exists is kept.
#   setup_heads.sh [<label>...]      labels as in common.sh ($HEADS; default all): for every head a detached worktree $S/wt_<label> and the build of SuffixTree.Esa.dll
#                                    with its dependencies in $S/esa_<label> (the way setup_builds.sh of S2.15 makes esa_new / esa_s1); then the in-process A/B client
#                                    (analysis/bench/abapp) in $S/abapp and the inputs of the cells: $S/cont (the container of prot_1m written by the S1 builder, hash checked; dna_10m and
#                                    prot_1m containers are the ones of S2.15), $S/pat (the pattern files of S2.15).
# The worktrees are removed at the end of the package (git worktree remove --force $S/wt_<label>).
set -eu
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
P="-c Release -p:NuGetAudit=false"
want=("$@"); [ ${#want[@]} -eq 0 ] && want=($HEADS)
cd "$ROOT"
for h in "${want[@]}"; do
  label=${h%%:*}; commit=${h#*:}; [ "$label" = "$h" ] && { for x in $HEADS; do [ "${x%%:*}" = "$h" ] && { label=$h; commit=${x#*:}; }; done; }
  [ -d "$S/wt_$label" ] || git worktree add --detach "$S/wt_$label" "$commit" > /dev/null 2>&1
  if [ ! -f "$S/esa_$label/SuffixTree.Esa.dll" ]; then
    ( cd "$S/wt_$label" && dotnet build src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj $P -o "$S/esa_$label" > "$S/build_esa_$label.log" 2>&1 ) || { echo "BUILD FAILED $label (see $S/build_esa_$label.log)"; exit 1; }
  fi
  echo "ready $label $(git -C "$S/wt_$label" rev-parse --short=8 HEAD)"
done
[ -f "$ABAPP/abapp.dll" ] || dotnet build "$ANALYSIS/bench/abapp/abapp.csproj" $P -o "$ABAPP" > "$S/build_abapp.log" 2>&1
mkdir -p "$CONT/work_dna_10m" "$CONT/work_prot_1m" "$PAT"
ln -sf /tmp/stbench/s25/work_dna_10m/out.sesa "$CONT/work_dna_10m/out.sesa"
[ -f "$CONT/work_prot_1m/out.sesa" ] || cp /tmp/stbench/s215/g5cont/work_prot_1m/out.sesa "$CONT/work_prot_1m/out.sesa"
[ -f "$PAT/pat_prot_1m.txt" ] || cp /tmp/stbench/s215/pat/pat_prot_1m.txt /tmp/stbench/s215/pat/pat_dna_10m.txt "$PAT/"
h=$(sha256sum "$CONT/work_prot_1m/out.sesa" | cut -c1-64)
[ "$h" = e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5 ] && echo "prot_1m container EQUAL to the reference (G0.1)" || { echo "prot_1m container DIFFERENT: $h"; exit 1; }
h=$(sha256sum "$CONT/work_dna_10m/out.sesa" | cut -c1-64)
[ "$h" = 21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026 ] && echo "dna_10m container EQUAL to the reference (G0.1)" || { echo "dna_10m container DIFFERENT: $h"; exit 1; }
echo "builds ready in $S"
