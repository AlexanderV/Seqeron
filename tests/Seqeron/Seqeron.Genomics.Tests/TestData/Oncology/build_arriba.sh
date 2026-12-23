#!/bin/bash
# Compiles the unmodified sources of Arriba v2.5.1 (without the main program) into <build directory>/libarriba.a; the headers of htslib are replaced by stub/.
# With the directories of htslib 1.22.1 and hat-trie 0.6.0 (the versions of Arriba's Makefile): everything but arriba.cpp, with the real headers. Use a separate build directory for it.
# Usage: build_arriba.sh <checkout of suhrig/arriba at v2.5.1> <build directory> [<htslib> <hat-trie>]
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; headers="-I$here/stub"; without='^(options|read_chimeric_alignments)\.cpp$'
[ $# -lt 4 ] || { headers="-I$(cd "$3" && pwd)/htslib -I$(cd "$3" && pwd) -I$(cd "$4" && pwd)/include/tsl"; without='^$'; }
mkdir -p "$2"; cd "$2"
stages=$(cd "$src" && grep -LE '^int main' *.cpp | grep -vE "$without" | sed 's/\.cpp$//')
[ -f libarriba.a ] || { printf '%s\n' $stages | xargs -P "$(nproc)" -I{} sh -c '[ -f {}.o ] || { g++ -std=c++11 -O1 -w $1 -I"$2" -c "$2/{}.cpp" -o {}.tmp && mv {}.tmp {}.o; }' sh "$headers" "$src"; ar rcs libarriba.a $(printf '%s.o ' $stages); }
