# build_scaffold_links_from_pairs

End-to-end SSPACE-Basic scaffolding links from unaligned read pairs (Boetzer et al. 2011): both mates are placed on the contigs, then the links of [build_scaffold_links](build_scaffold_links.md) are built.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `build_scaffold_links_from_pairs` |
| **Method ID** | `SequenceAssembler.BuildScaffoldLinksFromPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

End-to-end SSPACE-Basic scaffolding links from unaligned read pairs, as sspace 2.1.1 -x 0 computes them for one library (default placement 'sspace'): contigs shorter than minContigLength (-z) are removed before mapping, pairs with an N are dropped, both mates are mapped as bowtie -v maxMismatches -m 1 (Hamming distance, both strands, only reads with exactly one alignment) onto the first and last insert*(1+error)+200 bases of contigs longer than twice that + 100, and a pair needs both mates mapped. The placements feed build_scaffold_links, so counting, duplicate-pair filter, -k / -a filters, layout and options are those of build_scaffold_links; link indices refer to the input contigs; the result feeds scaffold_contigs. The generic placement models 'bowtie2' (Bowtie 2 end-to-end heuristic, the former default), 'bowtie2-exhaustive' and 'bowtie1-exact' place on the whole contigs and are not what SSPACE does. The result feeds `scaffold_contigs`. For several libraries, contig extension and the read-pair statistics use [sspace_scaffold](sspace_scaffold.md). The default was the Bowtie 2 placement until F2260 (ASSEMBLY-SCAFFOLD-001); it remains as `placement = bowtie2`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L114](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L114)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.7.1)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array<string> | Yes | Contig sequences (non-empty). |
| `pairs` | array<object> | Yes | Read pairs `{read1, read2}` in the library's sequenced orientation. |
| `insertMean` | number | Yes | Library insert size (> 0). |
| `insertStdDev` | number | Yes | Insert size standard deviation (>= 0). |
| `minLinks` | integer | No | SSPACE `-k` (default 5). |
| `maxLinkRatio` | number | No | SSPACE `-a` in [0, 1] (default 0.7). |
| `orientation` | string | No | `FR` (default), `RF`, `FF` or `RR`. |
| `minContigLength` | integer | No | SSPACE `-z` (default 0). |
| `insertSizeError` | number | No | Default `insertStdDev / insertMean`. |
| `maximumLikelihoodGaps` | boolean | No | GapEst ML gap (default false). |
| `reportStdDev` | boolean | No | `stdDev = insertStdDev / sqrt(links)` (default false). |
| `uniqueOnly` | boolean | No | Bowtie -m 1: use only uniquely placed mates (default true); false needs one of the generic placement models. |
| `placement` | string | No | Read mapping: 'sspace' (default, the SSPACE-Basic mapping step: bowtie -v maxMismatches -m 1 on contig edges; reproduces the real sspace 2.1.1 links, repeat decisions and read-pair statistics), 'bowtie2' (Bowtie 2 end-to-end heuristic search on whole contigs, reads with mismatches and indels are placed; the former default), 'bowtie2-exhaustive' (exhaustive end-to-end placement) or 'bowtie1-exact' (whole-read exact matches on whole contigs). |
| `maxMismatches` | integer | No | SSPACE -g (0-3): mismatches allowed per read, only with placement 'sspace' (default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `links` | array<object> | Links `{contig1, contig2, gapSize, contig1Reversed, contig2Reversed, weight, stdDev}`; the input format of `scaffold_contigs`. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: contigs or pairs is null, orientation not FR/RF/FF/RR, a contig is empty, a pair has a null mate |
| — | ArgumentOutOfRangeException: insertMean <= 0, insertStdDev < 0, minLinks < 1, maxLinkRatio outside [0, 1] |

## Examples

Twelve 250-bp fragments spanning the junction of two 300-bp contigs (genome = contig 0 + 40 bp + contig 1; mates 40 bp, FR) give one link `{contig1: 0, contig2: 1, weight: 12}` (test `BuildScaffoldLinksFromPairs_Binding_DelegatesToCore`).
