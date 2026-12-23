#!/bin/bash
# Compiles the unmodified sources of Arriba v2.5.1 (without the main program) into <build directory>/libarriba.a; the headers of htslib are replaced by stub/.
# Usage: build_arriba.sh <checkout of suhrig/arriba at v2.5.1> <build directory>
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; mkdir -p "$2"; cd "$2"
stages=$(cd "$src" && grep -LE '^int main' *.cpp | grep -vE '^(options|read_chimeric_alignments)\.cpp$' | sed 's/\.cpp$//')
[ -f libarriba.a ] || { printf '%s\n' $stages | xargs -P "$(nproc)" -I{} sh -c '[ -f {}.o ] || { g++ -std=c++11 -O1 -w -I"$1/stub" -I"$2" -c "$2/{}.cpp" -o {}.tmp && mv {}.tmp {}.o; }' sh "$here" "$src"; ar rcs libarriba.a $(printf '%s.o ' $stages); }
