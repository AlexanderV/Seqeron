# correct_spades_contigs

Correct substitutions and short indels of contigs or scaffolds with the reads, as the mismatch corrector of SPAdes 3.15.5 (spades-corrector-core, run by spades.py --careful / --mismatch-correction): every library is aligned to the contigs with the bwa mem port (pairs paired, other reads single-end), and every contig is rebuilt by per-base majority votes and, at polymorphic positions, read-pair linked votes. Sequences from any assembler are accepted. spades.py corrects with the input reads of all paired-end, high-quality mate-pair and single-read libraries; mate-pair (mp) libraries and merged reads are not used. In memory: for small to medium datasets.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `correct_spades_contigs` |
| **Method ID** | `SequenceAssembler.CorrectSpadesContigMismatches` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SpadesCorrector.cs#L25](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesCorrector.cs#L25)
- Algorithm: [De Bruijn graph assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array | Yes | The sequences to correct, in order (e.g. contigs.fasta or scaffolds.fasta). |
| `reads` | array | Yes | The reads of all libraries (as sequenced; not reverse-complemented). |
| `libraries` | array | No | Read libraries over reads {insertSize (> 0; only checked, bwa estimates it), insertSizeDeviation?, orientation? (fr default\|rf\|ff\|rr), readIndices? (flat mate pairs; omitted = consecutive mates of all reads, an even number of reads), type? (paired-end default\|hq-mate-pairs\|mate-pairs\|single, with readIndices = its reads), separateSingleReads?, mergedReadIndices?}; reads of no library are the unpaired reads (-s). Omitted = all reads are unpaired. |
| `threads` | integer | No | spades.py -t (default 16): sets the bwa mem batch size (10,000,000 bases per thread) and so the reads of one insert-size estimate; the computation itself is not parallelised by it. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array | The corrected sequences, in input order. |
| `changed` | array | Indices of the sequences that changed. |

## Errors

| Code | Message |
|------|---------|
| 4001 | No contig or read, threads below 1, or an invalid library (null entry, non-positive insert size, negative deviation, index outside reads, mate-pair libraries alone), as `spades.py` refuses them |

## Examples

### One contig with a wrong base and a paired library

The contig differs from the sequenced fragment at position 61 (1-based); seven read pairs (2 x 50 bases, insert 100) correct it, as `spades-corrector-core` 3.15.5 does.

**Input**

```json
{"contigs": ["ATCACATAGGTCCGTTTGCACCAAATCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGAGTGCATCAGCATAGGTAGTCTGCCAACCCGGCTAAATATATCCATCATATTTGGTCCATACGCGACGGAG"], "reads": ["ATCACATAGGTCCGTTTGCACCAAATCCGCTGGATGGGCGATCCGACGCG", "TATATTTAGCCGGGTTGGCAGACTACCTATGCTGATGCAGTCGGCGCCTA", "ATAGGTCCGTTTGCACCAAATCCGCTGGATGGGCGATCCGACGCGTAGGC", "ATGGATATATTTAGCCGGGTTGGCAGACTACCTATGCTGATGCAGTCGGC", "TCCGTTTGCACCAAATCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGA", "ATATGATGGATATATTTAGCCGGGTTGGCAGACTACCTATGCTGATGCAG", "TTGCACCAAATCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGACTGCA", "ACCAAATATGATGGATATATTTAGCCGGGTTGGCAGACTACCTATGCTGA", "CCAAATCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGACTGCATCAGC", "TATGGACCAAATATGATGGATATATTTAGCCGGGTTGGCAGACTACCTAT", "TCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGACTGCATCAGCATAGG", "TCGCGTATGGACCAAATATGATGGATATATTTAGCCGGGTTGGCAGACTA", "TGGATGGGCGATCCGACGCGTAGGCGCCGACTGCATCAGCATAGGTAGTC", "CTCCGTCGCGTATGGACCAAATATGATGGATATATTTAGCCGGGTTGGCA"], "libraries": [{"insertSize": 100}]}
```

**Output**

```json
{"contigs": ["ATCACATAGGTCCGTTTGCACCAAATCCGCTGGATGGGCGATCCGACGCGTAGGCGCCGACTGCATCAGCATAGGTAGTCTGCCAACCCGGCTAAATATATCCATCATATTTGGTCCATACGCGACGGAG"], "changed": [0]}
```
