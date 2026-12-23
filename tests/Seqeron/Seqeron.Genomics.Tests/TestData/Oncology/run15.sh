#!/bin/bash
# B23 WP15 (A2-14): prints the chained oracle, all stages of the unmodified Arriba v2.5.1 in the order of main() (see harness15.cpp).
# Usage: run15.sh <checkout of suhrig/arriba at v2.5.1> <build directory> <first case> <number of cases> [small] > cases.txt
# The locked file arriba_chain_oracle.txt.gz was made with select15.py from "run15.sh <arriba> <build> 0 400 small".
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; "$here/build_arriba.sh" "$1" "$2"; cd "$2"
# the annotation of the alignments is part of main(): taken from arriba.cpp without its progress messages
sed -n '/calculate sum of the lengths of all exons/,/gene->id = gene_id++/p' "$src/arriba.cpp" | grep -v 'cout <<' > annotate15.inc
[ chain15 -nt "$here/harness15.cpp" ] || g++ -std=c++11 -O2 -w -I"$here/stub" -I. -I"$src" -o chain15 "$here/harness15.cpp" libarriba.a
# Arriba orders genes and exons by their addresses in some places (gene sets of an alignment, exonic_length), so its result changes with the address space layout: fix the layout
mkdir -p "tmp$3"; setarch "$(uname -m)" -R ./chain15 "$3" "$4" "tmp$3" $5
