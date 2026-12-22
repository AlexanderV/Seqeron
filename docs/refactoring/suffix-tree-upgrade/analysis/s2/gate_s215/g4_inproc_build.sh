#!/usr/bin/env bash
# S2.15 row G4.1c (added after the run; PROGRESS-S2.md, "Rows added after the run"): the in-process A/B of the public in-memory build (analysis/s2/gate_s215/AbBuild): EsaSuffixTreeFactory.Create(text) of dna_10m,
# the S1 head (A) against the head (B) in ONE process, blocks A B B A, 30 blocks; and the null session (A = B = the S1 head). Rows -> <RESULTS_DIR>/results_s215_g4_inproc_build.txt.
# usage: g4_inproc_build.sh [<blocks, default 30>]         needs setup_builds.sh (esa_new, esa_s1) and `dotnet build AbBuild.csproj -c Release -o $S215_DIR/abbuild`
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
BLOCKS=${1:-30}; O=$RESULTS_DIR/results_s215_g4_inproc_build.txt
[ -f "$S/abbuild/AbBuild.dll" ] || dotnet build "$GATE_SRC/AbBuild/AbBuild.csproj" -c Release -o "$S/abbuild" -p:NuGetAudit=false > /dev/null 2>&1
{ echo "G4.1c head $(head_label) S1 head $(git -C "$S/wt_s1" rev-parse --short=8 HEAD) blocks $BLOCKS $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  quiet; drift g4_1c_start
  echo "null (A = B = the S1 head):"; dotnet "$S/abbuild/AbBuild.dll" "$D/data/dna_10m.txt" "$BLOCKS" "$ESA_S1" "$ESA_S1"
  echo "A = the S1 head, B = the head:"; dotnet "$S/abbuild/AbBuild.dll" "$D/data/dna_10m.txt" "$BLOCKS" "$ESA_S1" "$ESA_NEW"
  echo "null again (A = B = the S1 head):"; dotnet "$S/abbuild/AbBuild.dll" "$D/data/dna_10m.txt" "$BLOCKS" "$ESA_S1" "$ESA_S1"
  echo "A = the S1 head, B = the head, again:"; dotnet "$S/abbuild/AbBuild.dll" "$D/data/dna_10m.txt" "$BLOCKS" "$ESA_S1" "$ESA_NEW"
  drift g4_1c_end; } 2>&1 | tee "$O"
