# bismark_alignment_report

The alignment report of bismark (v0.24.2): _SE_report.txt / _PE_report.txt.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_alignment_report` |
| **Method ID** | `EpigeneticsAnalyzer.FormatBismarkAlignmentReport` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The Final Alignment report text of bismark --bowtie2 (v0.24.2), <input>_bismark_bt2_SE_report.txt or _PE_report.txt: header with the strand option and the aligner option string, sequences analysed, unique best hits and mapping efficiency (%.1f), no alignments, not unique, genomic sequence not extractable, the per-strand counts, and the Final Cytosine Methylation Report (counts per context and unknown context, percentages) over the methylation calls of the unique alignments. The reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs. The aligner option string is derived from the options (an option equal to its default cannot be told from an unset one: pass alignerOptions to print another string); the run time is the caller's. Give exactly one of reads or pairs.  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkAlignmentReport.cs#L72](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkAlignmentReport.cs#L72)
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
| `inputFile` | string | No (default reads.fq) | Name of the input file (mate 1 file for pairs) in the 'Bismark report for:' line |
| `inputFile2` | string | No (default reads_2.fq) | Name of the mate 2 file (pairs) |
| `genomeFolder` | string | No (default genome/) | Genome folder in the 'against the bisulfite genome of' line |
| `fastA` | boolean | No (default false) | The reads are FASTA (-f instead of -q in the option string) |
| `alignerOptions` | string | No | Print this aligner option string instead of the derived one |
| `elapsedSeconds` | integer | No (default 0) | Run time in seconds for the 'Bismark completed in' line |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string |  |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give exactly one of reads or pairs |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Single-end non-directional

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
  "inputFile": "reads.fq",
  "genomeFolder": "/genome/",
  "elapsedSeconds": 3
}
```

Output:

```json
{
  "text": "Bismark report for: reads.fq (version: v0.24.2)\nOption '--non_directional' specified: alignments to all strands were being performed (OT, OB, CTOT, CTOB)\nBismark was run with Bowtie 2 against the bisulfite genome of /genome/ with the specified options: -q --score-min L,0,-0.2 --ignore-quals\n\nFinal Alignment report\n======================\nSequences analysed in total:\t5\nNumber of alignments with a unique best hit from the different alignments:\t5\nMapping efficiency:\t100.0%\nSequences with no alignments under any condition:\t0\nSequences did not map uniquely:\t0\nSequences which were discarded because genomic sequence could not be extracted:\t0\n\nNumber of sequences with unique best (first) alignment came from the bowtie output:\nCT/CT:\t1\t((converted) top strand)\nCT/GA:\t1\t((converted) bottom strand)\nGA/CT:\t0\t(complementary to (converted) top strand)\nGA/GA:\t3\t(complementary to (converted) bottom strand)\n\nFinal Cytosine Methylation Report\n=================================\nTotal number of C's analysed:\t83\n\nTotal methylated C's in CpG context:\t9\nTotal methylated C's in CHG context:\t0\nTotal methylated C's in CHH context:\t2\nTotal methylated C's in Unknown context:\t0\n\nTotal unmethylated C's in CpG context:\t4\nTotal unmethylated C's in CHG context:\t13\nTotal unmethylated C's in CHH context:\t55\nTotal unmethylated C's in Unknown context:\t1\n\nC methylated in CpG context:\t69.2%\nC methylated in CHG context:\t0.0%\nC methylated in CHH context:\t3.5%\nC methylated in Unknown context (CN or CHN):\t0.0%\n\n\nBismark completed in 0d 0h 0m 3s\n"
}
```

### Paired-end directional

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
  "inputFile": "reads_1.fq",
  "inputFile2": "reads_2.fq",
  "genomeFolder": "/genome/",
  "elapsedSeconds": 75
}
```

Output:

```json
{
  "text": "Bismark report for: reads_1.fq and reads_2.fq (version: v0.24.2)\nBismark was run with Bowtie 2 against the bisulfite genome of /genome/ with the specified options: -q --score-min L,0,-0.2 --ignore-quals --no-mixed --no-discordant --dovetail --maxins 500\nOption '--directional' specified (default mode): alignments to complementary strands (CTOT, CTOB) were ignored (i.e. not performed)\n\nFinal Alignment report\n======================\nSequence pairs analysed in total:\t3\nNumber of paired-end alignments with a unique best hit:\t2\nMapping efficiency:\t66.7% \nSequence pairs with no alignments under any condition:\t1\nSequence pairs did not map uniquely:\t0\nSequence pairs which were discarded because genomic sequence could not be extracted:\t0\n\nNumber of sequence pairs with unique best (first) alignment came from the bowtie output:\nCT/GA/CT:\t2\t((converted) top strand)\nGA/CT/CT:\t0\t(complementary to (converted) top strand)\nGA/CT/GA:\t0\t(complementary to (converted) bottom strand)\nCT/GA/GA:\t0\t((converted) bottom strand)\n\nNumber of alignments to (merely theoretical) complementary strands being rejected in total:\t0\n\nFinal Cytosine Methylation Report\n=================================\nTotal number of C's analysed:\t38\n\nTotal methylated C's in CpG context:\t4\nTotal methylated C's in CHG context:\t1\nTotal methylated C's in CHH context:\t2\nTotal methylated C's in Unknown context:\t0\n\nTotal unmethylated C's in CpG context:\t1\nTotal unmethylated C's in CHG context:\t6\nTotal unmethylated C's in CHH context:\t24\nTotal unmethylated C's in Unknown context:\t0\n\nC methylated in CpG context:\t80.0%\nC methylated in CHG context:\t14.3%\nC methylated in CHH context:\t7.7%\nCan't determine percentage of methylated Cs in Unknown context (CN or CHN) if value was 0\n\n\nBismark completed in 0d 0h 1m 15s\n"
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [format_bismark_sam](format_bismark_sam.md)
- [align_bisulfite_reads](align_bisulfite_reads.md)
- [align_bisulfite_read_pairs](align_bisulfite_read_pairs.md)
- [bismark_summary_report](bismark_summary_report.md)
