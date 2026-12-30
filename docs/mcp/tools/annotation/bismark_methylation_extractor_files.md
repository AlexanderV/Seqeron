# bismark_methylation_extractor_files

Builds the context files of bismark_methylation_extractor (CpG_context_<sample>.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_methylation_extractor_files` |
| **Method ID** | `EpigeneticsAnalyzer.ToBismarkCallFiles, `EpigeneticsAnalyzer.GenerateExtractorFiles`` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the context files of bismark_methylation_extractor. Without perRead (aggregated mode): CpG_context_<sample>.txt, CHG_context_<sample>.txt, CHH_context_<sample>.txt, in the order the extractor hands them to bismark2bedGraph, from per-chromosome methylation sites such as the output of methylation_from_bisulfite_reads: every site gives one aggregated call row (chromosome, 1-based position = 0-based site position + 1, methylated = round(level x coverage), unmethylated = coverage - methylated); contexts without sites are omitted; other site types are ignored; pass the files as callFiles to bismark_bedgraph. With perRead = true: the raw files of the script (v0.24.2) for reads (or pairs) aligned like align_bisulfite_reads / align_bisulfite_read_pairs against referenceChromosomes — the per-read context files (read id, + methylated / - unmethylated, chromosome, 1-based position, call Z/z X/x H/h, in sequencing order; header line 'Bismark methylation extractor version v0.24.2' unless noHeader; strand-specific CpG_OT_ ... files, one file per context with comprehensive, Non_CpG_* with mergeNonCpG; empty files are not produced; with gzip the file is gzip compressed, given as Base64), <input>_splitting_report.txt and <input>.M-bias.txt, with the --ignore / --ignore_3prime (and _r2) trims and --include_overlap. Give exactly one of reads or pairs.  perRead options: yacht (--yacht, single-end: the single any_C_context_* file whose lines carry read start, read end and orientation, for nome_filtering), slam (SLAM-seq reads against a --slam genome; the call files hold the CpG-type Z / z calls of methylation_call_slam) and icpc (--icpc).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkReports.cs#L749](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkReports.cs#L749)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | array | No | Methylation sites per chromosome (0-based positions); aggregated mode |
| `sample` | string | No (default sample) | Sample part of the file names (aggregated mode) |
| `perRead` | boolean | No (default false) | Write the script's raw per-read files instead of the aggregated ones |
| `referenceChromosomes` | array | No | perRead: reference chromosomes (unique names) |
| `reads` | array | No | perRead: unaligned single-end reads |
| `pairs` | array | No | perRead: unaligned read pairs |
| `library` | string | No (default Directional) | perRead: library Directional (default), NonDirectional or Pbat |
| `local` | boolean | No (default false) | perRead: Bismark --local |
| `phred64` | boolean | No (default false) | perRead: Bismark --phred64-quals |
| `inputFile` | string | No (default reads_bismark_bt2.sam) | perRead: name of the Bismark result file the extractor is given; the output names derive from it |
| `comprehensive` | boolean | No (default false) | perRead: --comprehensive, one file per context |
| `mergeNonCpG` | boolean | No (default false) | perRead: --merge_non_CpG, CHG and CHH in Non_CpG_* files |
| `noHeader` | boolean | No (default false) | perRead: --no_header |
| `gzip` | boolean | No (default false) | perRead: --gzip |
| `ignoreFivePrime` | integer | No (default 0) | perRead: --ignore, first bases of read 1 ignored |
| `ignoreThreePrime` | integer | No (default 0) | perRead: --ignore_3prime |
| `ignoreFivePrimeRead2` | integer | No (default 0) | perRead: --ignore_r2 (pairs) |
| `ignoreThreePrimeRead2` | integer | No (default 0) | perRead: --ignore_3prime_r2 (pairs) |
| `includeOverlap` | boolean | No (default false) | perRead: --include_overlap (pairs) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array |  |
| `rawFiles` | array |  |

## Errors

| Code | Message |
|------|---------|
| 1003 | A chromosome needs a name and its sites |
| 1003 | Duplicate chromosome |
| 1003 | Unknown methylation type |
| 1003 | perRead needs referenceChromosomes, and exactly one of reads or pairs |
| `yacht` | boolean | No (default false) | perRead: --yacht (single-end only): one any_C_context_* file with the calls of every context and three more columns per line, read start, read end and read orientation; implies comprehensive and mergeNonCpG; the input of nome_filtering |
| `slam` | boolean | No (default false) | perRead: Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | perRead: Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### CpG and CHH sites of two chromosomes

Input:

```json
{
  "chromosomes": [
    {
      "chromosome": "chr1",
      "sites": [
        {
          "position": 9,
          "type": "CpG",
          "context": "CG",
          "methylationLevel": 0.5,
          "coverage": 4
        },
        {
          "position": 12,
          "type": "CHH",
          "context": "CAT",
          "methylationLevel": 0.25,
          "coverage": 4
        }
      ]
    },
    {
      "chromosome": "chr2",
      "sites": [
        {
          "position": 0,
          "type": "CpG",
          "context": "CG",
          "methylationLevel": 1.0,
          "coverage": 2
        }
      ]
    }
  ],
  "sample": "s1"
}
```

Output:

```json
{
  "files": [
    {
      "name": "CpG_context_s1.txt",
      "calls": [
        {
          "chromosome": "chr1",
          "position": 10,
          "methylated": 2,
          "unmethylated": 2
        },
        {
          "chromosome": "chr2",
          "position": 1,
          "methylated": 2,
          "unmethylated": 0
        }
      ]
    },
    {
      "name": "CHH_context_s1.txt",
      "calls": [
        {
          "chromosome": "chr1",
          "position": 13,
          "methylated": 1,
          "unmethylated": 3
        }
      ]
    }
  ]
}
```

### Per-read strand-specific files of single-end reads, with the splitting report and M-bias table

Input:

```json
{
  "perRead": true,
  "referenceChromosomes": [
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
  "inputFile": "reads_bismark_bt2.sam"
}
```

Output:

```json
{
  "files": [],
  "rawFiles": [
    {
      "name": "CHG_CTOB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0008_CTOB_chr2_116\t-\tchr2\t139\tx\nr0008_CTOB_chr2_116\t-\tchr2\t178\tx\nr0120_CTOB_chr1_13\t-\tchr1\t30\tx\nr0120_CTOB_chr1_13\t-\tchr1\t35\tx\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t48\tx\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t81\tx\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t95\tx\n"
    },
    {
      "name": "CHG_OB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0010_OB_chr2_26\t-\tchr2\t95\tx\nr0010_OB_chr2_26\t-\tchr2\t81\tx\nr0010_OB_chr2_26\t-\tchr2\t48\tx\n"
    },
    {
      "name": "CHG_OT_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0262_EDGE_OT_chr2_3\t-\tchr2\t5\tx\nr0262_EDGE_OT_chr2_3\t-\tchr2\t26\tx\nr0262_EDGE_OT_chr2_3\t-\tchr2\t46\tx\n"
    },
    {
      "name": "CHH_CTOB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0008_CTOB_chr2_116\t-\tchr2\t135\th\nr0008_CTOB_chr2_116\t-\tchr2\t136\th\nr0008_CTOB_chr2_116\t+\tchr2\t142\tH\nr0008_CTOB_chr2_116\t-\tchr2\t149\th\nr0008_CTOB_chr2_116\t-\tchr2\t152\th\nr0008_CTOB_chr2_116\t-\tchr2\t155\th\nr0008_CTOB_chr2_116\t-\tchr2\t158\th\nr0008_CTOB_chr2_116\t-\tchr2\t161\th\nr0008_CTOB_chr2_116\t-\tchr2\t164\th\nr0008_CTOB_chr2_116\t-\tchr2\t169\th\nr0008_CTOB_chr2_116\t-\tchr2\t170\th\nr0008_CTOB_chr2_116\t+\tchr2\t172\tH\nr0008_CTOB_chr2_116\t-\tchr2\t174\th\nr0008_CTOB_chr2_116\t-\tchr2\t179\th\nr0120_CTOB_chr1_13\t-\tchr1\t16\th\nr0120_CTOB_chr1_13\t-\tchr1\t40\th\nr0120_CTOB_chr1_13\t-\tchr1\t41\th\nr0120_CTOB_chr1_13\t-\tchr1\t51\th\nr0120_CTOB_chr1_13\t-\tchr1\t56\th\nr0120_CTOB_chr1_13\t-\tchr1\t57\th\nr0120_CTOB_chr1_13\t-\tchr1\t63\th\nr0120_CTOB_chr1_13\t-\tchr1\t71\th\nr0120_CTOB_chr1_13\t-\tchr1\t83\th\nr0120_CTOB_chr1_13\t-\tchr1\t90\th\nr0120_CTOB_chr1_13\t-\tchr1\t97\th\nr0120_CTOB_chr1_13\t-\tchr1\t98\th\nr0120_CTOB_chr1_13\t-\tchr1\t101\th\nr0120_CTOB_chr1_13\t-\tchr1\t108\th\nr0120_CTOB_chr1_13\t-\tchr1\t109\th\nr0120_CTOB_chr1_13\t-\tchr1\t113\th\nr0120_CTOB_chr1_13\t-\tchr1\t114\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t25\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t69\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t82\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t83\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t84\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t96\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t99\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t106\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t107\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t108\th\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t110\th\n"
    },
    {
      "name": "CHH_OB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0010_OB_chr2_26\t-\tchr2\t110\th\nr0010_OB_chr2_26\t-\tchr2\t108\th\nr0010_OB_chr2_26\t-\tchr2\t107\th\nr0010_OB_chr2_26\t-\tchr2\t106\th\nr0010_OB_chr2_26\t-\tchr2\t96\th\nr0010_OB_chr2_26\t-\tchr2\t84\th\nr0010_OB_chr2_26\t-\tchr2\t83\th\nr0010_OB_chr2_26\t-\tchr2\t82\th\nr0010_OB_chr2_26\t-\tchr2\t69\th\n"
    },
    {
      "name": "CHH_OT_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0262_EDGE_OT_chr2_3\t-\tchr2\t11\th\nr0262_EDGE_OT_chr2_3\t-\tchr2\t13\th\nr0262_EDGE_OT_chr2_3\t-\tchr2\t31\th\nr0262_EDGE_OT_chr2_3\t-\tchr2\t34\th\nr0262_EDGE_OT_chr2_3\t-\tchr2\t38\th\nr0262_EDGE_OT_chr2_3\t-\tchr2\t42\th\n"
    },
    {
      "name": "CpG_CTOB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0008_CTOB_chr2_116\t+\tchr2\t122\tZ\nr0008_CTOB_chr2_116\t+\tchr2\t182\tZ\nr0120_CTOB_chr1_13\t+\tchr1\t25\tZ\nr0120_CTOB_chr1_13\t+\tchr1\t53\tZ\nr0298_INDELC_CTOB_ins_22\t+\tchr2\t28\tZ\nr0298_INDELC_CTOB_ins_22\t-\tchr2\t37\tz\nr0298_INDELC_CTOB_ins_22\t+\tchr2\t62\tZ\nr0298_INDELC_CTOB_ins_22\t+\tchr2\t122\tZ\n"
    },
    {
      "name": "CpG_OB_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0010_OB_chr2_26\t+\tchr2\t122\tZ\nr0010_OB_chr2_26\t-\tchr2\t37\tz\nr0010_OB_chr2_26\t+\tchr2\t28\tZ\n"
    },
    {
      "name": "CpG_OT_reads_bismark_bt2.txt",
      "text": "Bismark methylation extractor version v0.24.2\nr0262_EDGE_OT_chr2_3\t-\tchr2\t27\tz\nr0262_EDGE_OT_chr2_3\t-\tchr2\t36\tz\n"
    },
    {
      "name": "reads_bismark_bt2_splitting_report.txt",
      "text": "reads_bismark_bt2.sam\n\nParameters used to extract methylation information:\nBismark Extractor Version: v0.24.2\nBismark result file: single-end (SAM format)\nOutput specified: strand-specific (default)\n\n\nProcessed 5 lines in total\nTotal number of methylation call strings processed: 5\n\nFinal Cytosine Methylation Report\n=================================\nTotal number of C's analysed:\t83\n\nTotal methylated C's in CpG context:\t9\nTotal methylated C's in CHG context:\t0\nTotal methylated C's in CHH context:\t2\n\nTotal C to T conversions in CpG context:\t4\nTotal C to T conversions in CHG context:\t13\nTotal C to T conversions in CHH context:\t55\n\nC methylated in CpG context:\t69.2%\nC methylated in CHG context:\t0.0%\nC methylated in CHH context:\t3.5%\n\n\n"
    },
    {
      "name": "reads_bismark_bt2.M-bias.txt",
      "text": "CpG context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t0\t\t0\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t3\t0\t100.00\t3\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t1\t0\t100.00\t1\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t1\t0.00\t1\n16\t0\t0\t\t0\n17\t0\t0\t\t0\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t0\t\t0\n24\t0\t1\t0.00\t1\n25\t0\t0\t\t0\n26\t0\t0\t\t0\n27\t0\t0\t\t0\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t1\t0.00\t1\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t2\t0\t100.00\t2\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t0\t\t0\n44\t0\t0\t\t0\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t1\t0\t100.00\t1\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n76\t0\t0\t\t0\n77\t0\t0\t\t0\n78\t0\t0\t\t0\n79\t0\t0\t\t0\n80\t0\t0\t\t0\n81\t0\t0\t\t0\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t0\t\t0\n85\t0\t0\t\t0\n86\t0\t0\t\t0\n87\t0\t0\t\t0\n88\t0\t0\t\t0\n89\t0\t0\t\t0\n90\t0\t1\t0.00\t1\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t0\t0\t\t0\n95\t0\t0\t\t0\n96\t0\t0\t\t0\n97\t0\t0\t\t0\n98\t0\t0\t\t0\n99\t1\t0\t100.00\t1\n100\t0\t0\t\t0\n101\t1\t0\t100.00\t1\n\nCHG context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t1\t0.00\t1\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t1\t0.00\t1\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t1\t0.00\t1\n23\t0\t2\t0.00\t2\n24\t0\t0\t\t0\n25\t0\t0\t\t0\n26\t0\t1\t0.00\t1\n27\t0\t0\t\t0\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t1\t0.00\t1\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t1\t0.00\t1\n44\t0\t0\t\t0\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t1\t0.00\t1\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t1\t0.00\t1\n61\t0\t0\t\t0\n62\t0\t1\t0.00\t1\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t1\t0.00\t1\n75\t0\t0\t\t0\n76\t0\t0\t\t0\n77\t0\t0\t\t0\n78\t0\t0\t\t0\n79\t0\t1\t0.00\t1\n80\t0\t0\t\t0\n81\t0\t0\t\t0\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t0\t\t0\n85\t0\t0\t\t0\n86\t0\t0\t\t0\n87\t0\t0\t\t0\n88\t0\t0\t\t0\n89\t0\t0\t\t0\n90\t0\t0\t\t0\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t0\t0\t\t0\n95\t0\t0\t\t0\n96\t0\t0\t\t0\n97\t0\t0\t\t0\n98\t0\t0\t\t0\n99\t0\t0\t\t0\n100\t0\t0\t\t0\n101\t0\t0\t\t0\n\nCHH context\n===========\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t0\t\t0\n3\t0\t2\t0.00\t2\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t1\t0.00\t1\n9\t0\t0\t\t0\n10\t0\t1\t0.00\t1\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t0\t\t0\n18\t0\t1\t0.00\t1\n19\t0\t1\t0.00\t1\n20\t0\t2\t0.00\t2\n21\t0\t1\t0.00\t1\n22\t0\t1\t0.00\t1\n23\t0\t0\t\t0\n24\t0\t0\t\t0\n25\t0\t0\t\t0\n26\t1\t0\t100.00\t1\n27\t0\t1\t0.00\t1\n28\t0\t2\t0.00\t2\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t1\t0.00\t1\n32\t0\t0\t\t0\n33\t0\t2\t0.00\t2\n34\t0\t0\t\t0\n35\t0\t1\t0.00\t1\n36\t0\t1\t0.00\t1\n37\t0\t0\t\t0\n38\t0\t1\t0.00\t1\n39\t0\t2\t0.00\t2\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t1\t0.00\t1\n43\t0\t1\t0.00\t1\n44\t0\t1\t0.00\t1\n45\t0\t2\t0.00\t2\n46\t0\t1\t0.00\t1\n47\t0\t2\t0.00\t2\n48\t0\t1\t0.00\t1\n49\t0\t0\t\t0\n50\t0\t1\t0.00\t1\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t1\t0.00\t1\n54\t0\t1\t0.00\t1\n55\t0\t0\t\t0\n56\t1\t0\t100.00\t1\n57\t0\t0\t\t0\n58\t0\t2\t0.00\t2\n59\t0\t0\t\t0\n60\t0\t1\t0.00\t1\n61\t0\t1\t0.00\t1\n62\t0\t1\t0.00\t1\n63\t0\t2\t0.00\t2\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t1\t0.00\t1\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t1\t0.00\t1\n76\t0\t0\t\t0\n77\t0\t1\t0.00\t1\n78\t0\t1\t0.00\t1\n79\t0\t0\t\t0\n80\t0\t0\t\t0\n81\t0\t0\t\t0\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t1\t0.00\t1\n85\t0\t2\t0.00\t2\n86\t0\t1\t0.00\t1\n87\t0\t1\t0.00\t1\n88\t0\t1\t0.00\t1\n89\t0\t1\t0.00\t1\n90\t0\t0\t\t0\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t0\t0\t\t0\n95\t0\t1\t0.00\t1\n96\t0\t1\t0.00\t1\n97\t0\t0\t\t0\n98\t0\t0\t\t0\n99\t0\t0\t\t0\n100\t0\t1\t0.00\t1\n101\t0\t1\t0.00\t1\n\n"
    }
  ]
}
```

### --comprehensive --merge_non_CpG --no_header on read pairs

Input:

```json
{
  "perRead": true,
  "referenceChromosomes": [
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
  "inputFile": "reads_1_bismark_bt2_pe.sam",
  "comprehensive": true,
  "mergeNonCpG": true,
  "noHeader": true
}
```

Output:

```json
{
  "files": [],
  "rawFiles": [
    {
      "name": "CpG_context_reads_1_bismark_bt2_pe.txt",
      "text": "p0075_OT_chr2_93_98\t-\tchr2\t121\tz\np0075_OT_chr2_93_98\t+\tchr2\t181\tZ\np0101_CTOB_chr1_188_244\t-\tchr1\t190\tz\np0101_CTOB_chr1_188_244\t-\tchr1\t273\tz\np0101_CTOB_chr1_188_244\t+\tchr1\t275\tZ\np0101_CTOB_chr1_188_244\t+\tchr1\t285\tZ\np0101_CTOB_chr1_188_244\t+\tchr1\t421\tZ\np0101_CTOB_chr1_188_244\t+\tchr1\t388\tZ\np0101_CTOB_chr1_188_244\t+\tchr1\t367\tZ\np0247_EDGE_OT_chr1_1_60\t+\tchr1\t24\tZ\np0247_EDGE_OT_chr1_1_60\t+\tchr1\t52\tZ\n"
    },
    {
      "name": "Non_CpG_context_reads_1_bismark_bt2_pe.txt",
      "text": "p0075_OT_chr2_93_98\t-\tchr2\t111\th\np0075_OT_chr2_93_98\t-\tchr2\t113\th\np0075_OT_chr2_93_98\t-\tchr2\t116\th\np0075_OT_chr2_93_98\t-\tchr2\t117\th\np0075_OT_chr2_93_98\t+\tchr2\t137\tX\np0075_OT_chr2_93_98\t-\tchr2\t188\th\np0075_OT_chr2_93_98\t-\tchr2\t187\th\np0075_OT_chr2_93_98\t-\tchr2\t176\tx\np0075_OT_chr2_93_98\t-\tchr2\t175\th\np0075_OT_chr2_93_98\t-\tchr2\t165\th\np0075_OT_chr2_93_98\t-\tchr2\t146\th\np0075_OT_chr2_93_98\t-\tchr2\t144\th\np0101_CTOB_chr1_188_244\t-\tchr1\t191\tx\np0101_CTOB_chr1_188_244\t-\tchr1\t195\th\np0101_CTOB_chr1_188_244\t-\tchr1\t206\th\np0101_CTOB_chr1_188_244\t-\tchr1\t207\th\np0101_CTOB_chr1_188_244\t-\tchr1\t217\th\np0101_CTOB_chr1_188_244\t-\tchr1\t223\tx\np0101_CTOB_chr1_188_244\t-\tchr1\t225\th\np0101_CTOB_chr1_188_244\t-\tchr1\t226\th\np0101_CTOB_chr1_188_244\t-\tchr1\t230\tx\np0101_CTOB_chr1_188_244\t-\tchr1\t251\th\np0101_CTOB_chr1_188_244\t-\tchr1\t252\th\np0101_CTOB_chr1_188_244\t-\tchr1\t264\th\np0101_CTOB_chr1_188_244\t-\tchr1\t269\th\np0101_CTOB_chr1_188_244\t+\tchr1\t282\tX\np0101_CTOB_chr1_188_244\t+\tchr1\t287\tH\np0101_CTOB_chr1_188_244\t-\tchr1\t428\th\np0101_CTOB_chr1_188_244\t+\tchr1\t423\tH\np0101_CTOB_chr1_188_244\t-\tchr1\t409\th\np0101_CTOB_chr1_188_244\t-\tchr1\t408\tx\np0101_CTOB_chr1_188_244\t-\tchr1\t394\th\np0101_CTOB_chr1_188_244\t-\tchr1\t376\th\np0101_CTOB_chr1_188_244\t-\tchr1\t375\tx\np0101_CTOB_chr1_188_244\t-\tchr1\t358\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t2\tx\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t17\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t19\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t26\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t28\tx\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t33\tx\np0247_EDGE_OT_chr1_1_60\t+\tchr1\t42\tH\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t43\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t45\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t48\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t60\th\np0247_EDGE_OT_chr1_1_60\t-\tchr1\t58\th\n"
    },
    {
      "name": "reads_1_bismark_bt2_pe_splitting_report.txt",
      "text": "reads_1_bismark_bt2_pe.sam\n\nParameters used to extract methylation information:\nBismark Extractor Version: v0.24.2\nBismark result file: paired-end (SAM format)\nOutput specified: comprehensive\nNo overlapping methylation calls specified\nMethylation in CHG and CHH context will be merged into \"non-CpG context\" output\n\n\nProcessed 3 lines in total\nTotal number of methylation call strings processed: 6\n\nFinal Cytosine Methylation Report\n=================================\nTotal number of C's analysed:\t58\n\nTotal methylated C's in CpG context:\t8\nTotal methylated C's in CHG context:\t2\nTotal methylated C's in CHH context:\t3\n\nTotal C to T conversions in CpG context:\t3\nTotal C to T conversions in CHG context:\t9\nTotal C to T conversions in CHH context:\t33\n\nC methylated in CpG context:\t72.7%\nC methylated in non-CpG context:\t10.6%\n\n\n"
    },
    {
      "name": "reads_1_bismark_bt2_pe.M-bias.txt",
      "text": "CpG context (R1)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t1\t0.00\t1\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t0\t\t0\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t1\t0\t100.00\t1\n24\t0\t0\t\t0\n25\t0\t0\t\t0\n26\t0\t0\t\t0\n27\t0\t0\t\t0\n28\t0\t1\t0.00\t1\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t0\t\t0\n44\t0\t0\t\t0\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n76\t0\t0\t\t0\n77\t0\t0\t\t0\n78\t0\t0\t\t0\n79\t0\t0\t\t0\n80\t0\t0\t\t0\n81\t0\t0\t\t0\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t0\t\t0\n85\t0\t1\t0.00\t1\n86\t0\t0\t\t0\n87\t1\t0\t100.00\t1\n88\t0\t0\t\t0\n89\t0\t0\t\t0\n90\t0\t0\t\t0\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t0\t0\t\t0\n95\t0\t0\t\t0\n96\t0\t0\t\t0\n97\t1\t0\t100.00\t1\n98\t0\t0\t\t0\n99\t0\t0\t\t0\n\nCHG context (R1)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t1\t0.00\t1\n2\t0\t0\t\t0\n3\t0\t1\t0.00\t1\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t0\t\t0\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t0\t\t0\n24\t0\t0\t\t0\n25\t0\t0\t\t0\n26\t0\t0\t\t0\n27\t0\t1\t0.00\t1\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t1\t0.00\t1\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t1\t0.00\t1\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t1\t0.00\t1\n43\t0\t0\t\t0\n44\t1\t0\t100.00\t1\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n76\t0\t0\t\t0\n77\t0\t0\t\t0\n78\t0\t0\t\t0\n79\t0\t0\t\t0\n80\t0\t0\t\t0\n81\t0\t0\t\t0\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t0\t\t0\n85\t0\t0\t\t0\n86\t0\t0\t\t0\n87\t0\t0\t\t0\n88\t0\t0\t\t0\n89\t0\t0\t\t0\n90\t0\t0\t\t0\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t1\t0\t100.00\t1\n95\t0\t0\t\t0\n96\t0\t0\t\t0\n97\t0\t0\t\t0\n98\t0\t0\t\t0\n99\t0\t0\t\t0\n\nCHH context (R1)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t0\t\t0\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t1\t0.00\t1\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t1\t0.00\t1\n17\t0\t0\t\t0\n18\t0\t3\t0.00\t3\n19\t0\t1\t0.00\t1\n20\t0\t1\t0.00\t1\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t1\t0.00\t1\n24\t0\t1\t0.00\t1\n25\t0\t1\t0.00\t1\n26\t0\t0\t\t0\n27\t0\t0\t\t0\n28\t0\t0\t\t0\n29\t0\t1\t0.00\t1\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t1\t0.00\t1\n38\t0\t1\t0.00\t1\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t1\t0\t100.00\t1\n42\t0\t1\t0.00\t1\n43\t0\t0\t\t0\n44\t0\t1\t0.00\t1\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t1\t0.00\t1\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t1\t0.00\t1\n64\t0\t1\t0.00\t1\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n76\t0\t1\t0.00\t1\n77\t0\t0\t\t0\n78\t0\t0\t\t0\n79\t0\t0\t\t0\n80\t0\t0\t\t0\n81\t0\t1\t0.00\t1\n82\t0\t0\t\t0\n83\t0\t0\t\t0\n84\t0\t0\t\t0\n85\t0\t0\t\t0\n86\t0\t0\t\t0\n87\t0\t0\t\t0\n88\t0\t0\t\t0\n89\t0\t0\t\t0\n90\t0\t0\t\t0\n91\t0\t0\t\t0\n92\t0\t0\t\t0\n93\t0\t0\t\t0\n94\t0\t0\t\t0\n95\t0\t0\t\t0\n96\t0\t0\t\t0\n97\t0\t0\t\t0\n98\t0\t0\t\t0\n99\t1\t0\t100.00\t1\n\nCpG context (R2)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t0\t\t0\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t1\t0\t100.00\t1\n11\t1\t0\t100.00\t1\n12\t1\t0\t100.00\t1\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t0\t\t0\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t0\t\t0\n24\t0\t0\t\t0\n25\t0\t0\t\t0\n26\t0\t0\t\t0\n27\t0\t0\t\t0\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t0\t\t0\n44\t0\t0\t\t0\n45\t1\t0\t100.00\t1\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t1\t0\t100.00\t1\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n\nCHG context (R2)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t0\t\t0\n3\t0\t0\t\t0\n4\t0\t0\t\t0\n5\t0\t0\t\t0\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t0\t0\t\t0\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t1\t0.00\t1\n17\t0\t0\t\t0\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t0\t\t0\n24\t0\t0\t\t0\n25\t0\t1\t0.00\t1\n26\t0\t0\t\t0\n27\t0\t0\t\t0\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t0\t\t0\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t0\t\t0\n44\t0\t0\t\t0\n45\t0\t0\t\t0\n46\t0\t0\t\t0\n47\t0\t0\t\t0\n48\t0\t0\t\t0\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t0\t\t0\n58\t0\t1\t0.00\t1\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t0\t\t0\n\nCHH context (R2)\n================\nposition\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n1\t0\t0\t\t0\n2\t0\t1\t0.00\t1\n3\t0\t0\t\t0\n4\t0\t2\t0.00\t2\n5\t0\t2\t0.00\t2\n6\t0\t0\t\t0\n7\t0\t0\t\t0\n8\t0\t0\t\t0\n9\t0\t0\t\t0\n10\t1\t0\t100.00\t1\n11\t0\t0\t\t0\n12\t0\t0\t\t0\n13\t0\t0\t\t0\n14\t0\t0\t\t0\n15\t0\t0\t\t0\n16\t0\t0\t\t0\n17\t0\t1\t0.00\t1\n18\t0\t0\t\t0\n19\t0\t0\t\t0\n20\t0\t0\t\t0\n21\t0\t0\t\t0\n22\t0\t0\t\t0\n23\t0\t0\t\t0\n24\t0\t1\t0.00\t1\n25\t0\t0\t\t0\n26\t0\t0\t\t0\n27\t0\t1\t0.00\t1\n28\t0\t0\t\t0\n29\t0\t0\t\t0\n30\t0\t0\t\t0\n31\t0\t0\t\t0\n32\t0\t0\t\t0\n33\t0\t0\t\t0\n34\t0\t0\t\t0\n35\t0\t0\t\t0\n36\t0\t0\t\t0\n37\t0\t0\t\t0\n38\t0\t0\t\t0\n39\t0\t1\t0.00\t1\n40\t0\t0\t\t0\n41\t0\t0\t\t0\n42\t0\t0\t\t0\n43\t0\t0\t\t0\n44\t0\t0\t\t0\n45\t0\t0\t\t0\n46\t0\t1\t0.00\t1\n47\t0\t0\t\t0\n48\t0\t1\t0.00\t1\n49\t0\t0\t\t0\n50\t0\t0\t\t0\n51\t0\t0\t\t0\n52\t0\t0\t\t0\n53\t0\t0\t\t0\n54\t0\t0\t\t0\n55\t0\t0\t\t0\n56\t0\t0\t\t0\n57\t0\t1\t0.00\t1\n58\t0\t0\t\t0\n59\t0\t0\t\t0\n60\t0\t0\t\t0\n61\t0\t0\t\t0\n62\t0\t0\t\t0\n63\t0\t0\t\t0\n64\t0\t0\t\t0\n65\t0\t0\t\t0\n66\t0\t0\t\t0\n67\t0\t0\t\t0\n68\t0\t0\t\t0\n69\t0\t0\t\t0\n70\t0\t0\t\t0\n71\t0\t0\t\t0\n72\t0\t0\t\t0\n73\t0\t0\t\t0\n74\t0\t0\t\t0\n75\t0\t1\t0.00\t1\n\n"
    }
  ]
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [bismark_bedgraph](bismark_bedgraph.md)
- [methylation_from_bisulfite_reads](methylation_from_bisulfite_reads.md)
- [bismark_methylation_calls](bismark_methylation_calls.md)
- [bismark_summary_report](bismark_summary_report.md)
