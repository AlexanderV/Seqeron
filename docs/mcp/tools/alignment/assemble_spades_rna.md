# assemble_spades_rna

De novo transcriptome assembly of RNA-Seq reads as rnaSPAdes of SPAdes 3.15.5 (`spades.py --rna`): returns transcripts.fasta, soft_filtered_transcripts.fasta and hard_filtered_transcripts.fasta with the SPAdes record names NODE_i_length_L_cov_C_gG_iI (gene G: transcripts sharing an edge longer than 300 bases; isoform I). Stages: k from the read length (about one third and one half of it, e.g. 33 and 49 for 100 bp), poly-A/T removers, the RNA graph simplification, gap closing, mismatch correction, pair info and isoform-resolving multi-path repeat resolution; BayesHammer does not run. Verified record for record (names, sequences, strand, order) against the real program run with one thread. In memory and single-threaded: meant for small to medium datasets. As rnaSPAdes, a dataset whose repeat resolution does not run (a paired library without an insert-size estimate: no edge of 500 bases or no properly mapped pair) or whose paths the filtration removes has no transcripts (before_rr.fasta is in outputFiles).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_spades_rna` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpadesRna` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SpadesRna.cs#L197](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesRna.cs#L197)
- Algorithm: [De Bruijn graph assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads of all libraries. Paired library: consecutive mates (read 2i, read 2i + 1; an even number of reads, as spades.py) unless libraries gives readIndices. Every read is cut to its longest stretch of A/C/G/T. |
| `libraries` | array | No | Paired-end libraries {insertSize, insertSizeDeviation?, orientation? (fr default\|rf\|ff\|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list, an even number of reads), type? (paired-end; single with readIndices)}; insertSize is only checked (SPAdes estimates it). Omitted or empty = all reads are unpaired (spades.py -s). Mate-pair libraries are refused, as by spades.py --rna. |
| `kSizes` | array | No | Strictly increasing odd k sizes (each >= 3); omitted = the rnaSPAdes choice from the read length. |
| `strandSpecificity` | string | No | spades.py --ss: none (default), fr (first read in the transcript orientation) or rf (first read antisense): splits edges by strand coverage and orients every transcript. |
| `coverageCutoff` | string | No | spades.py --cov-cutoff: off (default, omitted), auto or a positive coverage value. |
| `contigLibraries` | array | No | Further sequences {contigs, type (trusted-contigs default; untrusted-contigs, pacbio, nanopore, fl-rna)}: --trusted-contigs, --untrusted-contigs, --pacbio, --nanopore, --fl-rna (full-length transcripts, also added to the output). |
| `outputFiles` | boolean | No | Also return the files spades.py --rna writes (default false): 'files' [{name, content}]: transcripts.fasta, transcripts.paths, soft_filtered_transcripts.fasta, hard_filtered_transcripts.fasta, before_rr.fasta, assembly_graph.fastg, assembly_graph_with_scaffolds.gfa and assembly_graph_after_simplification.gfa; with strandSpecificity they are those of spades.py --ss. |
| `readCovThreshold` | integer | No | spades.py --read-cov-threshold (default 0 = off): the graph is built only from the reads whose median (k+1)-mer multiplicity is at least this. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `transcripts` | array | `transcripts.fasta`: name, sequence, gene, isoform, average (k+1)-mer coverage. |
| `softFilteredTranscripts` | array | `soft_filtered_transcripts.fasta` (milder path cleaning). |
| `hardFilteredTranscripts` | array | `hard_filtered_transcripts.fasta` (stricter path cleaning). |
| `kSizes` | array | The k values that were used. |
| `files` | array | With `outputFiles`: `[{name, content}]` of the files `spades.py --rna` writes. |

## Errors

| Code | Message |
|------|---------|
| 4001 | `SPAdes: No kmers were extracted from reads` - at a k no read or contig has k + 1 consecutive A/C/G/T (`spades-core`, kmer_index_builder) |
| 4001 | `SPAdes: Failed to determine read length for library #N` - a library has reads but none with an A, C, G or T |
| 4001 | `-k auto` leaves no usable k (reads of a few bases) |
| 4001 | invalid libraries (null entry, non-positive insert size, negative deviation, odd readIndices, index outside reads, mate-pair libraries), unknown strandSpecificity or contig library type, invalid k sizes |

## Examples

### One transcript from unpaired reads

Fourteen unpaired 50-base reads of one 141-base transcript (`spades.py --rna -s`, k = 29); `rnaspades.py -t 1` 3.15.5 writes the same records. Paired libraries go into `libraries`; repeat resolution then needs an insert-size estimate (edges of at least 500 bases), without which rnaSPAdes writes no transcripts.

**Input**

```json
{"reads": ["CTTGGGGATGAAGGCTCTGCCGGCTCCATATTACACGTCCCGTTCACGAA", "ATGAAGGCTCTGCCGGCTCCATATTACACGTCCCGTTCACGAAGCGTATT", "CTCTGCCGGCTCCATATTACACGTCCCGTTCACGAAGCGTATTTCTACAC", "GGCTCCATATTACACGTCCCGTTCACGAAGCGTATTTCTACACCCTCGAA", "TATTACACGTCCCGTTCACGAAGCGTATTTCTACACCCTCGAAGTAGCCA", "CGTCCCGTTCACGAAGCGTATTTCTACACCCTCGAAGTAGCCACATAGTT", "TTCACGAAGCGTATTTCTACACCCTCGAAGTAGCCACATAGTTAGCGGGC", "AGCGTATTTCTACACCCTCGAAGTAGCCACATAGTTAGCGGGCTGGCGTT", "TTCTACACCCTCGAAGTAGCCACATAGTTAGCGGGCTGGCGTTGATTCGT", "CCCTCGAAGTAGCCACATAGTTAGCGGGCTGGCGTTGATTCGTAGCGTCG", "AGTAGCCACATAGTTAGCGGGCTGGCGTTGATTCGTAGCGTCGCGACGTG", "ACATAGTTAGCGGGCTGGCGTTGATTCGTAGCGTCGCGACGTGAGAATGG", "TAGCGGGCTGGCGTTGATTCGTAGCGTCGCGACGTGAGAATGGATGCCCA", "CTGGCGTTGATTCGTAGCGTCGCGACGTGAGAATGGATGCCCATCTATAG"]}
```

**Output**

```json
{"transcripts": [{"name": "NODE_1_length_141_cov_2.625000_g0_i0", "sequence": "CTTGGGGATGAAGGCTCTGCCGGCTCCATATTACACGTCCCGTTCACGAAGCGTATTTCTACACCCTCGAAGTAGCCACATAGTTAGCGGGCTGGCGTTGATTCGTAGCGTCGCGACGTGAGAATGGATGCCCATCTATAG", "gene": 0, "isoform": 0, "coverage": 2.625}], "softFilteredTranscripts": [{"name": "NODE_1_length_141_cov_2.625000_g0_i0", "sequence": "CTTGGGGATGAAGGCTCTGCCGGCTCCATATTACACGTCCCGTTCACGAAGCGTATTTCTACACCCTCGAAGTAGCCACATAGTTAGCGGGCTGGCGTTGATTCGTAGCGTCGCGACGTGAGAATGGATGCCCATCTATAG", "gene": 0, "isoform": 0, "coverage": 2.625}], "hardFilteredTranscripts": [], "kSizes": [29]}
```
