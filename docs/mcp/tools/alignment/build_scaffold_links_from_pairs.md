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

Both mates of every pair are placed on the contigs with the Bowtie 2 end-to-end score model (as `calculate_coverage` `placementMode = end-to-end`: `--mp 6,2`, `--rdg/--rfg 5,3`, `--score-min L,-0.6,-0.6`). SSPACE-Basic maps with `bowtie -m 1`, so only uniquely placed mates are used (a mate with a valid alignment on more than one contig, or a second-best alignment on its contig, is dropped; `uniqueOnly = false` takes the best score, ties to the lower contig) and a pair needs both mates placed. The placements (reference footprint of each alignment; mate bases on the contig's forward strand for SSPACE's duplicate-pair filter) go to `build_scaffold_links`, so counting, `-k` / `-a` / `-z` filters, layout and options are those of that tool. The result feeds `scaffold_contigs`. Deviation: Bowtie 2's score model instead of Bowtie 1 `-v`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L105](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L105)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.7.1)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array<string> | Yes | Contig sequences (non-empty). |
| `pairs` | array<object> | Yes | Read pairs {read1, read2} in the library's sequenced orientation. |
| `insertMean` | number | Yes | Library insert size (SSPACE insert_size, > 0). |
| `insertStdDev` | number | Yes | Insert size standard deviation (>= 0; > 0 unless insertSizeError is given and the optional outputs are off). |
| `minLinks` | integer | No | SSPACE -k: minimum number of links (>= 1, default 5). (default: 5) |
| `maxLinkRatio` | number | No | SSPACE -a: maximum link ratio in [0, 1] (default 0.7). |
| `orientation` | string | No | Library orientation FR (default), RF, FF or RR (mate 1 then mate 2). |
| `minContigLength` | integer | No | SSPACE -z: contigs shorter than this are not scaffolded (default 0). |
| `insertSizeError` | number | No | SSPACE insert size error fraction (default insertStdDev/insertMean). |
| `maximumLikelihoodGaps` | boolean | No | Use the GapEst maximum-likelihood gap instead of the truncated mean distance (default false). |
| `reportStdDev` | boolean | No | Report stdDev = insertStdDev/sqrt(links) on each link (default false = 0). |
| `uniqueOnly` | boolean | No | Bowtie -m 1: use only uniquely placed mates (default true). |
| `placement` | string | No | Placement model: 'bowtie2' (default, Bowtie 2 end-to-end model with the Bowtie 2 heuristic search since R21b, reads with mismatches are placed), 'bowtie2-exhaustive' (the exhaustive end-to-end placement that was the default before R21b), 'bowtie1-exact' (whole-read exact matches only = SSPACE's default bowtie -v 0; reproduces the links and gaps of the real sspace 2.1.1 on every frozen run) or 'sspace' (the whole SSPACE-Basic mapping step: bowtie -v maxMismatches -m 1 on the first and last insert*(1+error)+200 bases of contigs longer than twice that + 100 only, pairs with an N dropped, reads reported as sequenced; reproduces the real sspace 2.1.1 links, repeat decisions and read-pair statistics). |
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
