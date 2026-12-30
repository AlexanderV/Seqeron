# bismark_nucleotide_coverage

bam2nuc: mono- and di-nucleotide coverage of the aligned reads against the genome (nucleotide_stats.txt, genomic_nucleotide_frequencies.txt).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bismark_nucleotide_coverage` |
| **Method ID** | `EpigeneticsAnalyzer.NucleotideCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

bam2nuc (v0.24.2): the mono- and di-nucleotide composition of the genomic sequence under the uniquely aligned reads (gapped, soft-clipped alignments are skipped; bottom-strand reads reverse-complemented) against the whole genome: 4 + 16 rows with sample count, percent (%.2f), genome count, percent, coverage (%.3f), the text of *.nucleotide_stats.txt and of genomic_nucleotide_frequencies.txt (characters other than N and words without N, per chromosome, sorted). The reads (or pairs) are aligned like align_bisulfite_reads / align_bisulfite_read_pairs. Give exactly one of reads or pairs. An empty sample is an error (the script divides by zero).  Options slam (--slam: SLAM-seq T->C / A->G conversion, genome prepared with --slam, calls of methylation_call_slam) and icpc (--icpc: read identifiers cut at the first space or tab) follow bismark.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkNucleotideCoverage.cs#L43](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkNucleotideCoverage.cs#L43)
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

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `rows` | array |  |
| `nucleotideStats` | string |  |
| `genomicNucleotideFrequencies` | string |  |

## Errors

| Code | Message |
|------|---------|
| 1003 | Give exactly one of reads or pairs |
| 1003 | no uniquely aligned ungapped read (the script divides by zero) |
| `slam` | boolean | No (default false) | Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam |
| `icpc` | boolean | No (default false) | Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores |

## Examples

### Single-end non-directional reads on a two-chromosome genome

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
  "library": "NonDirectional"
}
```

Output:

```json
{
  "rows": [
    {
      "word": "A",
      "sampleCount": 68,
      "samplePercent": 30.088495575221238,
      "genomicCount": 257,
      "genomicPercent": 31.341463414634145,
      "coverage": 0.26459143968871596
    },
    {
      "word": "C",
      "sampleCount": 50,
      "samplePercent": 22.123893805309734,
      "genomicCount": 171,
      "genomicPercent": 20.853658536585368,
      "coverage": 0.29239766081871343
    },
    {
      "word": "G",
      "sampleCount": 39,
      "samplePercent": 17.256637168141594,
      "genomicCount": 152,
      "genomicPercent": 18.536585365853657,
      "coverage": 0.2565789473684211
    },
    {
      "word": "T",
      "sampleCount": 69,
      "samplePercent": 30.530973451327434,
      "genomicCount": 240,
      "genomicPercent": 29.26829268292683,
      "coverage": 0.2875
    },
    {
      "word": "AA",
      "sampleCount": 17,
      "samplePercent": 7.623318385650224,
      "genomicCount": 79,
      "genomicPercent": 9.657701711491443,
      "coverage": 0.21518987341772153
    },
    {
      "word": "AC",
      "sampleCount": 16,
      "samplePercent": 7.174887892376682,
      "genomicCount": 53,
      "genomicPercent": 6.47921760391198,
      "coverage": 0.3018867924528302
    },
    {
      "word": "AG",
      "sampleCount": 15,
      "samplePercent": 6.726457399103139,
      "genomicCount": 48,
      "genomicPercent": 5.8679706601467,
      "coverage": 0.3125
    },
    {
      "word": "AT",
      "sampleCount": 20,
      "samplePercent": 8.968609865470851,
      "genomicCount": 76,
      "genomicPercent": 9.290953545232274,
      "coverage": 0.2631578947368421
    },
    {
      "word": "CA",
      "sampleCount": 16,
      "samplePercent": 7.174887892376682,
      "genomicCount": 61,
      "genomicPercent": 7.45721271393643,
      "coverage": 0.26229508196721313
    },
    {
      "word": "CC",
      "sampleCount": 9,
      "samplePercent": 4.0358744394618835,
      "genomicCount": 32,
      "genomicPercent": 3.9119804400977993,
      "coverage": 0.28125
    },
    {
      "word": "CG",
      "sampleCount": 6,
      "samplePercent": 2.690582959641256,
      "genomicCount": 28,
      "genomicPercent": 3.4229828850855744,
      "coverage": 0.21428571428571427
    },
    {
      "word": "CT",
      "sampleCount": 19,
      "samplePercent": 8.52017937219731,
      "genomicCount": 50,
      "genomicPercent": 6.112469437652812,
      "coverage": 0.38
    },
    {
      "word": "GA",
      "sampleCount": 14,
      "samplePercent": 6.278026905829597,
      "genomicCount": 48,
      "genomicPercent": 5.8679706601467,
      "coverage": 0.2916666666666667
    },
    {
      "word": "GC",
      "sampleCount": 12,
      "samplePercent": 5.381165919282512,
      "genomicCount": 29,
      "genomicPercent": 3.545232273838631,
      "coverage": 0.41379310344827586
    },
    {
      "word": "GG",
      "sampleCount": 3,
      "samplePercent": 1.345291479820628,
      "genomicCount": 35,
      "genomicPercent": 4.278728606356968,
      "coverage": 0.08571428571428572
    },
    {
      "word": "GT",
      "sampleCount": 9,
      "samplePercent": 4.0358744394618835,
      "genomicCount": 39,
      "genomicPercent": 4.767726161369193,
      "coverage": 0.23076923076923078
    },
    {
      "word": "TA",
      "sampleCount": 20,
      "samplePercent": 8.968609865470851,
      "genomicCount": 69,
      "genomicPercent": 8.43520782396088,
      "coverage": 0.2898550724637681
    },
    {
      "word": "TC",
      "sampleCount": 12,
      "samplePercent": 5.381165919282512,
      "genomicCount": 56,
      "genomicPercent": 6.845965770171149,
      "coverage": 0.21428571428571427
    },
    {
      "word": "TG",
      "sampleCount": 14,
      "samplePercent": 6.278026905829597,
      "genomicCount": 40,
      "genomicPercent": 4.88997555012225,
      "coverage": 0.35
    },
    {
      "word": "TT",
      "sampleCount": 21,
      "samplePercent": 9.417040358744394,
      "genomicCount": 75,
      "genomicPercent": 9.168704156479217,
      "coverage": 0.28
    }
  ],
  "nucleotideStats": "(di-)nucleotide\tcount sample\tpercent sample\tcount genomic\tpercent genomic\tcoverage\nA\t68\t30.09\t257\t31.34\t0.265\nC\t50\t22.12\t171\t20.85\t0.292\nG\t39\t17.26\t152\t18.54\t0.257\nT\t69\t30.53\t240\t29.27\t0.287\nAA\t17\t7.62\t79\t9.66\t0.215\nAC\t16\t7.17\t53\t6.48\t0.302\nAG\t15\t6.73\t48\t5.87\t0.312\nAT\t20\t8.97\t76\t9.29\t0.263\nCA\t16\t7.17\t61\t7.46\t0.262\nCC\t9\t4.04\t32\t3.91\t0.281\nCG\t6\t2.69\t28\t3.42\t0.214\nCT\t19\t8.52\t50\t6.11\t0.380\nGA\t14\t6.28\t48\t5.87\t0.292\nGC\t12\t5.38\t29\t3.55\t0.414\nGG\t3\t1.35\t35\t4.28\t0.086\nGT\t9\t4.04\t39\t4.77\t0.231\nTA\t20\t8.97\t69\t8.44\t0.290\nTC\t12\t5.38\t56\t6.85\t0.214\nTG\t14\t6.28\t40\t4.89\t0.350\nTT\t21\t9.42\t75\t9.17\t0.280\n",
  "genomicNucleotideFrequencies": "A\t257\nAA\t79\nAC\t53\nAG\t48\nAT\t76\nC\t171\nCA\t61\nCC\t32\nCG\t28\nCT\t50\nG\t152\nGA\t48\nGC\t29\nGG\t35\nGT\t39\nT\t240\nTA\t69\nTC\t56\nTG\t40\nTT\t75\n"
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [format_bismark_sam](format_bismark_sam.md)
- [align_bisulfite_reads](align_bisulfite_reads.md)
