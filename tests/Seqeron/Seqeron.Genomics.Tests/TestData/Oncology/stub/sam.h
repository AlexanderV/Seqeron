// the declarations of htslib that the Arriba sources need to compile without it: the CIGAR macros (sam.h of htslib) and types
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
