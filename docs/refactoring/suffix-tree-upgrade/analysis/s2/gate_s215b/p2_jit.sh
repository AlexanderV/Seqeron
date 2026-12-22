#!/usr/bin/env bash
# S2.15b P2y: the size of the optimized (Tier1) code of the methods on the locate path as the JIT makes it, for the S1 head and for the head <label>: one process of LocateProbe per build (A = B = the build, 4 threads,
# 3 blocks), DOTNET_JitDisasmSummary with DOTNET_JitStdOutFile; the lines of the methods of the path are listed with their IL size and code size. Reads the JIT's own listing only; nothing is measured in time.
#   p2_jit.sh <label> [<out file>]        default out: $RESULTS_DIR/results_s215b_p2_jit_<label>.txt
set -u
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
label=${1:?label}; out=${2:-$RESULTS_DIR/results_s215b_p2_jit_$label.txt}; PROBE=$S/probe/LocateProbe.dll; TEXT=$D/data/prot_1m.txt; tmp=$(mktemp -d "$S/jit_XXXX")
for l in s1 "$label"; do
  A=$(esa_dir "$l")
  DOTNET_JitStdOutFile=$tmp/$l.txt DOTNET_JitDisasmSummary=1 DOTNET_JitDisasm="FindAllOccurrences" dotnet "$PROBE" "$PAT/pat_prot_1m.txt" locate 4 0.4 3 "$A|mem:$TEXT" "$A|mem:$TEXT" > /dev/null 2>&1
done
{
  echo "S2.15b P2y: Tier1 code sizes of the locate path (JIT summary of one process per build; two load contexts per process, hence two lines per method); head $label, S1 head s1"
  for l in s1 "$label"; do
    echo "== $l"
    grep -E '^ *[0-9]+: JIT compiled' "$tmp/$l.txt" | sed -E 's/^ *[0-9]+: JIT compiled //; s/SuffixTree\.Esa\.//g' | grep -E 'Tier1' | grep -E 'EsaSuffixTree:FindAllOccurrences\(System.String\)|EsaIndex:FindAllOccurrences|EsaIndex:TryMatch|EsaIndex:Descend\[TaggedChild|SaView:ToArray|SaView:CopyTo|CompactLcp:get_Item\(int\)|CompactLcp:BaseValue' | sed -E 's/System\.ReadOnlySpan`1\[char\]/ROS<char>/g; s/System\.ReadOnlySpan`1\[byte\]/ROS<byte>/g' | cut -c1-200 | sort
  done
} > "$out"; cat "$out"; rm -rf "$tmp"
