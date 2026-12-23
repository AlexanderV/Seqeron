#!/bin/bash
# B23 WP18 (A2-1): prints the oracle from SAM records to the final list of events: the whole program of Arriba v2.5.1, unmodified, on random input (see harness18.cpp).
# Usage: run18.sh <checkout of suhrig/arriba at v2.5.1> <htslib 1.22.1> <hat-trie 0.6.0> <build directory> <first case> <number of cases> [rows] > cases.txt     (rows: with the lines of the output files)
# OUTPUT_FUSIONS: object file that replaces output_fusions.o (use a separate build directory for it).
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; hts=$(cd "$2" && pwd); trie=$(cd "$3" && pwd); "$here/build_arriba.sh" "$1" "$4" "$hts" "$trie"; cd "$4"
[ -f "$hts/libhts.a" ] || (cd "$hts" && ./configure --disable-bz2 --disable-lzma --disable-libcurl --without-libdeflate --disable-gcs --disable-s3 --disable-plugins && make -j "$(nproc)" libhts.a) > htslib.log 2>&1
F="-std=c++11 -O2 -w -I$hts/htslib -I$hts -I$trie/include/tsl -I$src"
# three names of arriba.cpp are replaced: the harness calls main() and prints the state after reading and before writing
[ -f main18.o ] || g++ $F -Dmain=arriba_main -Dread_chimeric_alignments=hooked_read_chimeric_alignments -Dwrite_fusions_to_file=hooked_write_fusions_to_file -c "$src/arriba.cpp" -o main18.o
[ from18 -nt "$here/harness18.cpp" ] || g++ $F -o from18 "$here/harness18.cpp" $OUTPUT_FUSIONS main18.o libarriba.a "$hts/libhts.a" -lz -lpthread
mkdir -p "tmp18_$5"; ./from18 "$5" "$6" "tmp18_$5" ${7:+rows}
