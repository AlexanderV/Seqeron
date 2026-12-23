#!/bin/bash
# B23 WP15 (A2-14): compiles the unmodified Arriba v2.5.1 stages and prints the chained oracle (see harness15.cpp).
# Usage: run15.sh <checkout of suhrig/arriba at v2.5.1> <build directory> <first case> <number of cases> [small] > cases.txt
# The locked file arriba_chain_oracle.txt.gz was made with select15.py from "run15.sh <arriba> <build> 0 400 small".
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd)/source; mkdir -p "$2/stub"; cd "$2"
# htslib is needed for the CIGAR macros and the four-bit base table only
cat > stub/sam.h <<'H'
#pragma once
#include <cstdint>
#include <string>
#define BAM_CMATCH 0
#define BAM_CINS 1
#define BAM_CDEL 2
#define BAM_CREF_SKIP 3
#define BAM_CSOFT_CLIP 4
#define BAM_CHARD_CLIP 5
#define BAM_CPAD 6
#define BAM_CEQUAL 7
#define BAM_CDIFF 8
#define BAM_FPAIRED 1
#define BAM_FPROPER_PAIR 2
#define BAM_FREVERSE 16
#define BAM_CIGAR_TYPE 0x3C1A7
#define bam_cigar_op(c) ((c)&0xf)
#define bam_cigar_oplen(c) ((c)>>4)
#define bam_cigar_gen(l,o) (((l)<<4)|(o))
#define bam_cigar_type(o) (BAM_CIGAR_TYPE>>((o)<<1)&3)
typedef struct { int32_t tid; int32_t pos; uint16_t flag; uint32_t n_cigar; } bam1_core_t;
typedef struct bam1_t { bam1_core_t core; uint32_t* cigar; } bam1_t;
#define bam_get_cigar(b) ((b)->cigar)
H
cat > stub/bgzf.h <<'H'
#pragma once
typedef struct BGZF_s { int x; } BGZF;
inline BGZF* bgzf_open(const char*, const char*) { return nullptr; }
inline int bgzf_read(BGZF*, void*, unsigned) { return -1; }
inline int bgzf_close(BGZF*) { return 0; }
H
# the annotation of the alignments is part of main(): taken from arriba.cpp without its progress messages
sed -n '/calculate sum of the lengths of all exons/,/gene->id = gene_id++/p' "$src/arriba.cpp" | grep -v 'cout <<' > annotate15.inc
stages="annotation assembly fusions merge_adjacent_fusions read_compressed_file read_stats select_best $(cd "$src" && ls filter_*.cpp recover_*.cpp | sed 's/\.cpp$//')"
for s in $stages; do [ -f "$s.o" ] || g++ -std=c++11 -O2 -w -Istub -I"$src" -c "$src/$s.cpp" -o "$s.o"; done
[ chain15 -nt "$here/harness15.cpp" ] || g++ -std=c++11 -O2 -w -Istub -I. -I"$src" -o chain15 "$here/harness15.cpp" $(for s in $stages; do echo "$s.o"; done)
mkdir -p "tmp$3"; ./chain15 "$3" "$4" "tmp$3" $5
