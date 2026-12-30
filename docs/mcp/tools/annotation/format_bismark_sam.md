# format_bismark_sam

The SAM output of bismark (v0.24.2): NM, MD, XM, XR, XG, XA/XB, RG, YS tags, FLAG 0/16 or 99/147/163/83, header; optionally as the BAM of `bismark --bam`.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `format_bismark_sam` |
| **Method ID** | `EpigeneticsAnalyzer.FormatBismarkSam` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The SAM text bismark --bowtie2 --sam (v0.24.2) writes: the reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs and every uniquely aligned one becomes a record — FLAG 0/16 (single-end) or 99/147, 163/83, 147/99, 83/163 for OT, CTOB, CTOT, OB pairs (67/131, 115/179 with oldFlag, which needs no dovetail), the bismark MAPQ, CIGAR, RNEXT '=', PNEXT, TLEN, the read in forward orientation with its qualities (I for FASTA), and the tags NM:i (Hamming distance plus deleted bases), MD:Z, XM:Z (methylation calls with U/u for an unknown context), XR:Z, XG:Z, then XA:Z/XB:Z (nonBisulfiteMismatchTags, --non_bs_mm), RG:Z (readGroup, --rg_tag), YS:Z (strandId, --strandID). Header: @HD VN:1.0 SO:unsorted, @SQ per chromosome, optional @RG, @PG ID:Bismark VN:v0.24.2 CL with the caller-supplied commandLine (noHeader = --sam-no-hd). Give exactly one of reads or pairs.  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkSam.cs#L102](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkSam.cs#L102)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | Yes | Reference chromosomes (unique names) |
| `reads` | array | No | Unaligned single-end reads (name, sequence, optional Phred+33 qualities) |
| `pairs` | array | No | Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities) |
| `library` | string | No (default Directional) | Library: Directional (default), NonDirectional or Pbat |
| `scoreMinIntercept` | number | No | Bismark --score_min intercept; default 0 end-to-end, 20 local |
| `scoreMinSlope` | number | No | Bismark --score_min slope; default -0.2 end-to-end, 8 local |
| `local` | boolean | No (default false) | Bismark --local |
| `phred64` | boolean | No (default false) | Bismark --phred64-quals |
| `minFragmentLength` | integer | No (default 0) | Bismark -I / --minins (pairs); default 0 |
| `maxFragmentLength` | integer | No (default 500) | Bismark -X / --maxins (pairs); default 500 |
| `dovetail` | boolean | No (default true) | Bismark --no_dovetail turns this off (pairs); default true |
| `seedLength` | integer | No | Bismark -L; default 22 / 20 local |
| `seedMismatches` | integer | No (default 0) | Bismark -N; default 0 |
| `maxDpFailures` | integer | No (default 15) | Bismark -D; default 15 |
| `reseeds` | integer | No (default 2) | Bismark -R; default 2 |
| `readGapOpen` | integer | No (default 5) | Bismark --rdg open; default 5 |
| `readGapExtend` | integer | No (default 3) | Bismark --rdg extend; default 3 |
| `referenceGapOpen` | integer | No (default 5) | Bismark --rfg open; default 5 |
| `referenceGapExtend` | integer | No (default 3) | Bismark --rfg extend; default 3 |
| `commandLine` | string | No (default ) | Text of the @PG CL field after 'bismark ' (the command line of the run; Bismark prints the user's arguments) |
| `noHeader` | boolean | No (default false) | Bismark --sam-no-hd: no header lines |
| `nonBisulfiteMismatchTags` | boolean | No (default false) | Bismark --non_bs_mm: XA:Z (single-end) / XA:Z + XB:Z (pairs) mismatch counts; needs end-to-end alignments |
| `readGroup` | boolean | No (default false) | Bismark --rg_tag: RG:Z tag and @RG header line |
| `readGroupId` | string | No | Bismark --rg_id |
| `readGroupSample` | string | No | Bismark --rg_sample |
| `strandId` | boolean | No (default false) | Bismark --strandID: YS:Z strand tag on pairs |
| `oldFlag` | boolean | No (default false) | Bismark --old_flag: FLAG 67/131/115/179 and /1 /2 name suffixes (pairs, needs dovetail off) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lines` | array |  |
| `bamBase64` | string | The BAM file `bismark --bam` writes (`samtools view -bSh` of the SAM), base64; only with `bam`. Its uncompressed content equals `samtools view -b` of the SAM text on the 15 real bismark runs of the oracle; the compressed bytes depend on the deflate level |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give exactly one of reads or pairs; bam together with noHeader |
| 1003 | oldFlag together with dovetail, or a read-group sample without the id, or an invalid option combination of the script |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |
| `bam` | boolean | No (default false) | Bismark --bam: also return the alignments as a binary BAM file (`bamBase64`); not with `noHeader` |

## Examples

### Single-end non-directional: five reads, the OB read with a deletion and an insertion

Input:

```json
{
  "chromosomes": [
    {
      "name": "chr1",
      "sequence": "GCAGATAGGAGTTAAGCACTTTTCGCTCAGTACTGTAAAGGCCTCATCTTGCGAAGGCTCATGCTCACTTGTCAATCACTAAGATTAAAGACTAATGGTAGATTCTAGGAATGGATTAGTTTAACAGTCAACCGCCATTTCCGGCAATACACCATAATTGGGTAGAATAGACACATTGTTGTTGAATTCGGCATGAACCAAACAAGGATATCTTATGTCTCAGTGGACTGCCTATCATTTATCTAACAATGGTACTTACATATGAAATGTCCGCGTACTCAGACGAGAGGATCGGGCATTTTTTGTTTCTGAGAATTAAATTCTGAATACCAGAACTTCATCTTGCCCATCCGGTAAGTTTAATACGATAAACAGGCAATTTTAAACGATCAAGCACTTTCCAAACAGGATTACTATTCCGAGAATTGTCATCAACCACGTCCAACGATTCGGCTCAGGGCTCGATAACGATCAAATTAGGGACCTGCAACACACACTTCTGAATTATCGGTACTCCGAATCGTCTACCTCTCTTTTTAGAGAGCTAAATTTACCCTTAG"
    },
    {
      "name": "chr2",
      "sequence": "CTTGCTGAATCTCTTATTAGTTTTGCCGTACATCTCGCTATCAATCAGATAATTTATACCCGTAATTTGATATTTAATCTGGGGAATCACATCTGGAAGAATAATGGGTGCTCTACCTATCGTTAAATATTTAAGGCAGTTGTCACTTGTAGTTGTAGTTGATGCAAAGGTGTGCCAGGTCGTATACCAATAGAAACCATAACTAAAGCAGTACCAGAATGACGTCAATTAAACATTACCAAAAGACTACGCCCAAAGGA"
    }
  ],
  "reads": [
    {
      "name": "r0008_CTOB_chr2_116",
      "sequence": "CTATCGTTAAATATTTAAAACAATTGTCACTTATAATTATAATTAATACAAAAATGTACCAAATCGTATACCAAT",
      "qualities": "F>AI66.4>A=DABG>F,/5<D75;/@<@/,CF/HB584A4A?79:8BC>,2CI>/>4.6E?7@+@3C:86AF4B"
    },
    {
      "name": "r0010_OB_chr2_26",
      "sequence": "TTTAACGATAGGTAGAGTATTTATTATTTTATTTAGATGTGATTTTTTAGATTAAATATTAAATTGGGTATAAATTATTTGATTGATAGTGAGATGTACG",
      "qualities": "GCA3F7@755DH8G9EB?E,7E059A9=5.,?7.:<5./911@<?4A41E;F>CD34/,9H592F6GE6FA/?<>E;2==0/:?5;600AB53AE33:9F"
    },
    {
      "name": "r0120_CTOB_chr1_13",
      "sequence": "AAACACTTTTCGCTCAATACTATAAAAACCTCATCTTACGAAAACTCATACTCACTTATCAATCACTAAAATTAAAAACTAATAATAAATTCTAAAAATAA",
      "qualities": "<I,3EH5FG>:0@,2ID<FIB</-C+8,9:>?7:74,AC=B4-=@24=@7B8=H1DE<:0H;--@>72/I1F242H<==/7I95,DF41759BBF5+C77D"
    },
    {
      "name": "r0262_EDGE_OT_chr2_3",
      "sequence": "GTTGAATTTTTTATTAGTTTTGTTGTATATTTTGTTATTAATTAGATAAT",
      "qualities": ";C4B4,;,H/>E.C<A?,ED58I.C6?==@6-7CH/36A2-C6-++GF5@"
    },
    {
      "name": "r0298_INDELC_CTOB_ins_22",
      "sequence": "TTACCGTACATCTCACTATCAATCAAATAATTTATACCCGTAATTTAATATTTAATCCTAAAAAATCACATCTAAAAAAATAATAAATACTCTACCTATCG",
      "qualities": "@387+=IF.EB6-GFH4.0C,=,0F;C>CHF,-@,6>>5;3@.87.232B@74=10708.,A6<;C87;1H193C606:,=:--F67@5>1-93C;101@<"
    }
  ],
  "library": "NonDirectional",
  "commandLine": "--bowtie2 --sam --non_directional -o out genome reads.fq"
}
```

Output:

```json
{
  "lines": [
    "@HD\tVN:1.0\tSO:unsorted",
    "@SQ\tSN:chr1\tLN:560",
    "@SQ\tSN:chr2\tLN:260",
    "@PG\tID:Bismark\tVN:v0.24.2\tCL:\"bismark --bowtie2 --sam --non_directional -o out genome reads.fq\"",
    "r0008_CTOB_chr2_116\t16\tchr2\t117\t42\t75M\t*\t0\t0\tCTATCGTTAAATATTTAAAACAATTGTCACTTATAATTATAATTAATACAAAAATGTACCAAATCGTATACCAAT\tF>AI66.4>A=DABG>F,/5<D75;/@<@/,CF/HB584A4A?79:8BC>,2CI>/>4.6E?7@+@3C:86AF4B\tNM:i:14\tMD:Z:18G0G2G9G2G2G2G2G2G4G0G3G3G0G12\tXM:Z:.....Z............hh..x..H......h..h..h..h..h..h....hh.H.h...xh..Z.........\tXR:Z:GA\tXG:Z:GA",
    "r0010_OB_chr2_26\t16\tchr2\t27\t0\t35M2D34M1I30M\t*\t0\t0\tCGTACATCTCACTATCAATCAAATAATTTATACCCAATTTAATATTTAATCTAAAAAATCACATCTAAATAAAATAATAAATACTCTACCTATCGTTAAA\tF9:33EA35BA006;5?:/0==2;E><?/AF6EG6F295H9,/43DC>F;E14A4?<@119/.5<:.7?,.5=9A950E7,E?BE9G8HD557@7F3ACG\tNM:i:17\tMD:Z:10G10G13^GT5G11G0G0G0G10G0G2G6G0G0G1G17\tXM:Z:.Z........z..........x..................h...........xhhh..........xh...u......hhh.h...........Z.....\tXR:Z:CT\tXG:Z:GA",
    "r0120_CTOB_chr1_13\t16\tchr1\t14\t42\t101M\t*\t0\t0\tAAACACTTTTCGCTCAATACTATAAAAACCTCATCTTACGAAAACTCATACTCACTTATCAATCACTAAAATTAAAAACTAATAATAAATTCTAAAAATAA\t<I,3EH5FG>:0@,2ID<FIB</-C+8,9:>?7:74,AC=B4-=@24=@7B8=H1DE<:0H;--@>72/I1F242H<==/7I95,DF41759BBF5+C77D\tNM:i:19\tMD:Z:2G13G4G4G0G9G4G0G5G7G11G6G6G0G2G6G0G3G0G0\tXM:Z:..h........Z....x....x....hh.........h.Z..hh.....h.......h...........h......h......hh..h......hh...hh\tXR:Z:GA\tXG:Z:GA",
    "r0262_EDGE_OT_chr2_3\t0\tchr2\t4\t42\t50M\t*\t0\t0\tGTTGAATTTTTTATTAGTTTTGTTGTATATTTTGTTATTAATTAGATAAT\t;C4B4,;,H/>E.C<A?,ED58I.C6?==@6-7CH/36A2-C6-++GF5@\tNM:i:11\tMD:Z:1C5C1C12C0C3C2C1C1C3C3C7\tXM:Z:.x.....h.h............xz...h..h.z.h...h...x.......\tXR:Z:CT\tXG:Z:CT",
    "r0298_INDELC_CTOB_ins_22\t16\tchr2\t23\t24\t56M1I44M\t*\t0\t0\tTTACCGTACATCTCACTATCAATCAAATAATTTATACCCGTAATTTAATATTTAATCCTAAAAAATCACATCTAAAAAAATAATAAATACTCTACCTATCG\t@387+=IF.EB6-GFH4.0C,=,0F;C>CHF,-@,6>>5;3@.87.232B@74=10708.,A6<;C87;1H193C606:,=:--F67@5>1-93C;101@<\tNM:i:16\tMD:Z:2G11G10G20G11G0G0G0G10G0G2G6G0G0G1G12\tXM:Z:..h..Z........z..........x.............Z......h............xhhh..........xh..h......hhh.h...........Z\tXR:Z:GA\tXG:Z:GA"
  ]
}
```

### Paired-end non-directional with the read-group header and the --strandID tag

Input:

```json
{
  "chromosomes": [
    {
      "name": "chr1",
      "sequence": "GCAGATAGGAGTTAAGCACTTTTCGCTCAGTACTGTAAAGGCCTCATCTTGCGAAGGCTCATGCTCACTTGTCAATCACTAAGATTAAAGACTAATGGTAGATTCTAGGAATGGATTAGTTTAACAGTCAACCGCCATTTCCGGCAATACACCATAATTGGGTAGAATAGACACATTGTTGTTGAATTCGGCATGAACCAAACAAGGATATCTTATGTCTCAGTGGACTGCCTATCATTTATCTAACAATGGTACTTACATATGAAATGTCCGCGTACTCAGACGAGAGGATCGGGCATTTTTTGTTTCTGAGAATTAAATTCTGAATACCAGAACTTCATCTTGCCCATCCGGTAAGTTTAATACGATAAACAGGCAATTTTAAACGATCAAGCACTTTCCAAACAGGATTACTATTCCGAGAATTGTCATCAACCACGTCCAACGATTCGGCTCAGGGCTCGATAACGATCAAATTAGGGACCTGCAACACACACTTCTGAATTATCGGTACTCCGAATCGTCTACCTCTCTTTTTAGAGAGCTAAATTTACCCTTAG"
    },
    {
      "name": "chr2",
      "sequence": "CTTGCTGAATCTCTTATTAGTTTTGCCGTACATCTCGCTATCAATCAGATAATTTATACCCGTAATTTGATATTTAATCTGGGGAATCACATCTGGAAGAATAATGGGTGCTCTACCTATCGTTAAATATTTAAGGCAGTTGTCACTTGTAGTTGTAGTTGATGCAAAGGTGTGCCAGGTCGTATACCAATAGAAACCATAACTAAAGCAGTACCAGAATGACGTCAATTAAACATTACCAAAAGACTACGCCCAAAGGA"
    }
  ],
  "pairs": [
    {
      "name": "p0075_OT_chr2_93_98",
      "sequence1": "TGGAAGAATAAGGGGTGTTTTATTTATTGTTAAATATTTAAGGCAGTTGT",
      "sequence2": "ATTAATATACGACCTAACACACCTTTACATCAACTACAACTACAAATAAC",
      "qualities1": "0=<93EEF,7E=?:>013<.G1@.4GE2=>@02G769>-,5.8E?3C?6=",
      "qualities2": "<70=C3I,.I-/69G73;+A-A.I?:7C=-C6A>>;215+?G/;;H,2C:"
    },
    {
      "name": "p0101_CTOB_chr1_188_244",
      "sequence1": "CAACATAAACCAAACAAAAATATCTTATATCTCAATAAACTACCTATCATTTATCTAACAATAATACTTACATATAAAATATCCACGTACTCAGACGAGA",
      "sequence2": "ATGATAATTCTCGGAATAGTAATTTTGTTTGAAAAGTGTTTGATCGTTTAAACTTGTTTGTTTATCGTATTAAAT",
      "qualities1": "5A6G=.C6-41@?@1EH<A8@6.@+?22A?IF6EHFD?7/C>>7<,4-<.9?E9=14?@A<;D32E@B8E+=F:.@@8+B>H85:;15;=></DF=E;9A",
      "qualities2": "+.CAA702@C,+.>;+A:8>,/IB9@2C689<C=+98,/CDC:DH;1->EGG@BB5HI=92=/;CGB9+FB2HE<"
    },
    {
      "name": "p0247_EDGE_OT_chr1_1_60",
      "sequence1": "TAGATAGGAGTTAAGTATTTTTCGTTTAGTATTGTAAAGGCTTTATTTTG",
      "sequence2": "TAAACCTTCGCAAAATAAAGCCTTTACAATACTAAACGAAAAATACTTAA",
      "qualities1": "5CFG;+30A38HC119H5.H6DCFG=?-2F03A+B?G=G2>39EAC;12=",
      "qualities2": "C1-9BC0IEHB/;B.A14C5F>C81-=0F97B-+D13=;3?3?20,4F40"
    }
  ],
  "library": "NonDirectional",
  "readGroup": true,
  "strandId": true,
  "commandLine": "--bowtie2 --sam --non_directional --rg_tag --strandID -o out genome -1 reads_1.fq -2 reads_2.fq"
}
```

Output:

```json
{
  "lines": [
    "@HD\tVN:1.0\tSO:unsorted",
    "@SQ\tSN:chr1\tLN:560",
    "@SQ\tSN:chr2\tLN:260",
    "@RG\tPL:ILLUMINA\tID:SAMPLE\tSM:SAMPLE",
    "@PG\tID:Bismark\tVN:v0.24.2\tCL:\"bismark --bowtie2 --sam --non_directional --rg_tag --strandID -o out genome -1 reads_1.fq -2 reads_2.fq\"",
    "p0075_OT_chr2_93_98\t99\tchr2\t94\t40\t50M\t=\t142\t98\tTGGAAGAATAAGGGGTGTTTTATTTATTGTTAAATATTTAAGGCAGTTGT\t0=<93EEF,7E=?:>013<.G1@.4GE2=>@02G769>-,5.8E?3C?6=\tNM:i:6\tMD:Z:11T5C1C2C0C3C22\tXM:Z:.................h.h..hh...z...............X......\tXR:Z:CT\tXG:Z:CT\tRG:Z:SAMPLE\tYS:Z:OT",
    "p0075_OT_chr2_93_98\t147\tchr2\t142\t40\t50M\t=\t94\t-98\tGTTATTTGTAGTTGTAGTTGATGTAAAGGTGTGTTAGGTCGTATATTAAT\t:C2,H;;/G?+512;>>A6C-=C7:?I.A-A+;37G96/-I.,I3C=07<\tNM:i:7\tMD:Z:2C1C18C9C0C10C0C3\tXM:Z:..h.h..................h.........hx....Z.....hh...\tXR:Z:GA\tXG:Z:CT\tRG:Z:SAMPLE\tYS:Z:OT",
    "p0101_CTOB_chr1_188_244\t163\tchr1\t189\t24\t100M\t=\t358\t244\tCAACATAAACCAAACAAAAATATCTTATATCTCAATAAACTACCTATCATTTATCTAACAATAATACTTACATATAAAATATCCACGTACTCAGACGAGA\t5A6G=.C6-41@?@1EH<A8@6.@+?22A?IF6EHFD?7/C>>7<,4-<.9?E9=14?@A<;D32E@B8E+=F:.@@8+B>H85:;15;=></DF=E;9A\tNM:i:15\tMD:Z:1G0G3G10G0G9G5G1G0G3G20G0G11G4G3G15\tXM:Z:.zx...h..........hh.........h.....x.hh...x....................hh...........h....h...z.Z......X..Z.H.\tXR:Z:GA\tXG:Z:GA\tRG:Z:SAMPLE\tYS:Z:CTOB",
    "p0101_CTOB_chr1_188_244\t83\tchr1\t358\t24\t75M\t=\t189\t-244\tATTTAATACGATAAACAAACAAGTTTAAACGATCAAACACTTTTCAAACAAAATTACTATTCCGAGAATTATCAT\t<EH2BF+9BGC;/=29=IH5BB@GGE>-1;HD:CDC/,89+=C<986C2@9BI/,>8:A+;>.+,C@207AAC.+\tNM:i:9\tMD:Z:0G16G0G3T13G6C6G0G18G4\tXM:Z:h........Z.......xh...........Z.....h.............xh...........Z.H....h....\tXR:Z:CT\tXG:Z:GA\tRG:Z:SAMPLE\tYS:Z:CTOB",
    "p0247_EDGE_OT_chr1_1_60\t99\tchr1\t2\t42\t50M\t=\t12\t60\tTAGATAGGAGTTAAGTATTTTTCGTTTAGTATTGTAAAGGCTTTATTTTG\t5CFG;+30A38HC119H5.H6DCFG=?-2F03A+B?G=G2>39EAC;12=\tNM:i:9\tMD:Z:0C14C1C6C1C4C9C1C2C3\tXM:Z:x..............h.h....Z.h.x....x........Hh.h..h...\tXR:Z:CT\tXG:Z:CT\tRG:Z:SAMPLE\tYS:Z:OT",
    "p0247_EDGE_OT_chr1_1_60\t147\tchr1\t12\t42\t50M\t=\t2\t-60\tTTAAGTATTTTTCGTTTAGTATTGTAAAGGCTTTATTTTGCGAAGGTTTA\t04F4,02?3?3;=31D+-B79F0=-18C>F5C41A.B;/BHEI0CB9-1C\tNM:i:10\tMD:Z:5C1C6C1C4C9C1C2C9C1C1\tXM:Z:.....h.h....Z.h.x....x........Hh.h..h...Z.....h.h.\tXR:Z:GA\tXG:Z:CT\tRG:Z:SAMPLE\tYS:Z:OT"
  ]
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [align_bisulfite_reads](align_bisulfite_reads.md)
- [align_bisulfite_read_pairs](align_bisulfite_read_pairs.md)
- [bismark_alignment_report](bismark_alignment_report.md)
- [bismark_methylation_calls](bismark_methylation_calls.md)
