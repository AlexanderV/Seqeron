#!/bin/bash
# Shared helpers of the S2 hand-off package (work package S2.16); sourced by s2.sh and by preflight.sh --stage s2 after s1blib.sh. Nothing here sends anything anywhere.
# The numbers are the limits of the code of S2 (IndexLimits.cs) and the measurements of S2.8, S2.14b and S2.15; each line says where it comes from.

# the largest text of a container with 4-byte positions (IndexLimits.MaxContainer4 = 2^32 - 4): what the builder writes (no builder writes width 5, owner decision O2) and the header reader accepts
S2_LIMIT_CONTAINER4=4294967292
# the longest text of the Structure level (IndexLimits.MaxStructureLevel = 2^36): the bitmap of n + 1 bits is one array
S2_LIMIT_STRUCTURE=68719476736
# the longest container that the 32-bit surface (SuffixIndexFactory.Open) opens (IndexLimits.MaxFacadeText); above it only SuffixIndexFactory.OpenIndex, the long surface
S2_LIMIT_FACADE=2147483590
# the longest container whose inverse suffix array the heap holds (IndexLimits.PackHeapLimit = 2^28): RankOf and ExtendLeft are unsupported above it
S2_LIMIT_PACKHEAP=268435456
# the scratch of the Structure level: 12 bytes a symbol, 14 above 2^32 - 4 symbols (the S2.8 note: "12 - 14 bytes per symbol"); the scratch of the builder at its peak: 12 (SesaBuilder.ScratchBytesPerChar, S2.15 measured 12.00)
S2_STRUCT_SCRATCH_BPC=12
S2_STRUCT_SCRATCH_BPC_WIDE=14
# a reported (never gated) bound for the RssAnon of the Structure level: n / 8 bytes of bitmap + 0.3 bytes a symbol of garbage of the per-chunk readers (the S2.8 note: "about 1.3 GB in all at 3x10^9") + 100 MB
S2_STRUCT_RSS_GARBAGE_BPC=0.3
S2_STRUCT_RSS_BASE=100000000

# the width of the container's positions that the builder writes for n symbols (4 up to 2^32 - 4, no writer above)
s2_width_for() { if [ "$1" -le "$S2_LIMIT_CONTAINER4" ]; then echo 4; else echo none; fi; }

# bytes of container per symbol by kind and profile: Full = the S1 figure of container_bpc (MEASURED), Core = Full without PSI (4 bytes a symbol)
s2_container_bpc() { # KIND PROFILE
  local full; full=$(container_bpc "$1")
  if [ "${2:-full}" = core ]; then awk -v f="$full" 'BEGIN { printf "%.2f", f - 4 }'; else echo "$full"; fi
}

# s2_struct_scratch N -> bytes of scratch of the Structure level (--work)
s2_struct_scratch() { awk -v n="$1" -v lim="$S2_LIMIT_CONTAINER4" -v a="$S2_STRUCT_SCRATCH_BPC" -v b="$S2_STRUCT_SCRATCH_BPC_WIDE" 'BEGIN { printf "%.0f", n * (n > lim ? b : a) }'; }

# s2_bitmap N -> bytes of the permutation bitmap of the Structure level (n + 1 bits)
s2_bitmap() { awk -v n="$1" 'BEGIN { printf "%.0f", (n + 1) / 8 }'; }

# s2_struct_rss_model N -> bytes: the reported bound of the Structure level's RssAnon
s2_struct_rss_model() { awk -v n="$1" -v g="$S2_STRUCT_RSS_GARBAGE_BPC" -v b="$S2_STRUCT_RSS_BASE" 'BEGIN { printf "%.0f", n / 8 + n * g + b }'; }

# s2_need_bytes N KIND PROFILE [FASTA_BYTES] -> the disk that one S2 run needs at its peak on the data volume: the text, the container (reserved from the start), the larger of the two scratches (the build's, 12 bytes a
# symbol, is removed when the build ends; the Structure level's comes after it), a FASTA input when there is one (and its cleaned text), and 2 GB + 2 % of margin
s2_need_bytes() {
  awk -v n="$1" -v c="$(s2_container_bpc "$2" "${3:-full}")" -v bs="$S1B_SCRATCH_BPC" -v ss="$(s2_struct_scratch "$1")" -v fa="${4:-0}" \
    'BEGIN { s = (n * bs > ss) ? n * bs : ss; printf "%.0f", (n * (1 + c) + s + fa) * 1.02 + 2e9 }'
}

# run_label for S2: the kind, the size, the profile when it is Core, the tag
s2_label() { # KIND N PROFILE TAG
  local l="$1-n$2"
  [ "${3:-full}" = core ] && l="$l-core"
  [ -n "${4:-}" ] && l="$l-$4"
  echo "$l"
}
