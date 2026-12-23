#!/bin/bash
# B23 WP17 (A2-1, A2-7): prints the oracle from the GTF file and the chimeric alignments to the events of the unmodified Arriba v2.5.1 (see harness17.cpp).
# Usage: run17.sh <checkout of suhrig/arriba at v2.5.1> <build directory> <first case> <number of cases> > cases.txt
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; "$here/build_arriba.sh" "$1" "$2"; cd "$2"
[ from17 -nt "$here/harness17.cpp" ] || {
	# parts of files that need all of htslib: the annotation of the alignments in main() without its progress messages, and two functions of read_chimeric_alignments.cpp
	sed -n '/calculate sum of the lengths of all exons/,/gene->id = gene_id++/p' "$src/arriba.cpp" | grep -v 'cout <<' > annotate17.inc
	sed -n '/^void assign_strands_from_strandedness/,$p' "$src/read_chimeric_alignments.cpp" > strands17.inc; grep -q '^unsigned int mark_multimappers' strands17.inc
	g++ -std=c++11 -O2 -w -I"$here/stub" -I. -I"$src" -o from17 "$here/harness17.cpp" libarriba.a; }
mkdir -p "tmp17_$3"; ./from17 "$3" "$4" "tmp17_$3"
