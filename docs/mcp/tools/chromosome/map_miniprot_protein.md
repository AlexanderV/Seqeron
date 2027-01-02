# map_miniprot_protein

miniprot's search layer for one protein (lh3/miniprot mp_idx_build / mp_map up to mp_align): the assembly is sketched by clean ORFs (stop-free stretches of at least minOrfLength codons per frame, reduced 13-letter alphabet, k-mer k, hash, modimizer sample 1/2^M) into blocks of 2^blockBits nt on both strands; the protein's sampled k-mers are looked up with the box-plot occurrence cut-off, chained at block level (pre-chain) and base level (mp_chain), turned into regions (mp_reg_gen_from_block, mp_set_parent, mp_select_sub -p/-N), refined (re-sketch of the genomic stretch at k = kmer2 and re-chaining) and given the extension window that mp_align aligns. Returns the index size, the query sketch size, the occurrence cut-off, anchor and chain counts and the regions (contig, strand, 0-based half-open contig span, protein span, chain score, anchors, primary/secondary parent) with their alignment windows. Use find_spliced_protein_hits with search = miniprot for the full alignment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `map_miniprot_protein` |
| **Method ID** | `GenomeAssemblyAnalyzer.MapMiniprotProtein` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

miniprot's search layer for one protein (lh3/miniprot mp_idx_build / mp_map up to mp_align): the assembly is sketched by clean ORFs (stop-free stretches of at least minOrfLength codons per frame, reduced 13-letter alphabet, k-mer k, hash, modimizer sample 1/2^M) into blocks of 2^blockBits nt on both strands; the protein's sampled k-mers are looked up with the box-plot occurrence cut-off, chained at block level (pre-chain) and base level (mp_chain), turned into regions (mp_reg_gen_from_block, mp_set_parent, mp_select_sub -p/-N), refined (re-sketch of the genomic stretch at k = kmer2 and re-chaining) and given the extension window that mp_align aligns. Returns the index size, the query sketch size, the occurrence cut-off, anchor and chain counts and the regions (contig, strand, 0-based half-open contig span, protein span, chain score, anchors, primary/secondary parent) with their alignment windows. Use find_spliced_protein_hits with search = miniprot for the full alignment.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.MiniprotIndex.cs#L865](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.MiniprotIndex.cs#L865)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `protein` | string | Yes | Protein sequence (amino-acid letters, non-empty). |
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `kmer` | integer | No | k-mer size of the index, -k (default 6, 1..7). |
| `modBit` | integer | No | Modimizer bits, -M: sample rate 1/2^M (default 1). |
| `blockBits` | integer | No | Bits per block, -b (default 8). |
| `minOrfLength` | integer | No | Minimum ORF length to index in codons, -L (default 30). |
| `maxIntron` | integer | No | Maximum intron size, -G (default 200000). |
| `kmer2` | integer | No | k-mer size of the refinement round, -l (default 5). |
| `spliced` | boolean | No | Spliced chaining (default true; false = --no-splice). |
| `preChain` | boolean | No | Block-level pre-chaining (default true; false = --no-pre-chain). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number, default 1 = Standard (miniprot -T). |
| `maxOccurrence` | integer | No | miniprot -c: maximum occurrence of an indexed k-mer used as a seed (default 20000). |
| `maxGap` | integer | No | miniprot -g: maximum gap on the protein in residues (default 1000). |
| `maxExtension` | integer | No | miniprot -e: maximum extension at the ends (omit for 10000). |
| `minChainCount` | integer | No | miniprot -n: minimum anchors per chain (default 3). |
| `minChainScore` | integer | No | miniprot -m: minimum chain score (default 0). |
| `maxChainSkip` | integer | No | miniprot --max-skip: chaining predecessors skipped before stopping (default 25). |
| `chainLogCoefficient` | number | No | miniprot -w: weight of the log gap penalty of chaining (default 0.75). |
| `primaryRatio` | number | No | miniprot -p: a secondary chain must score at least this fraction of its primary (default 0.7). |
| `maxSecondary` | integer | No | miniprot -N: secondary chains kept (default 30). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `blockCount` | integer | Blocks of both strands (`n_block`). |
| `kmerBlockPairs` | integer | (k-mer, block) pairs of the index (`n_kb`). |
| `querySketchSize` | integer | Sampled k-mers of the protein. |
| `maxOccurrence` | integer | Per-k-mer occurrence cut-off (`mp_cal_max_occ` capped by `-c`). |
| `anchorCount` | integer | Anchors collected from the index. |
| `preChainedAnchorCount` | integer | Anchors left after the block-level pre-chain. |
| `chainCount` | integer | Chains of the base-level chaining. |
| `regions` | array<object> | Refined regions: `sequenceId`, `strand`, `start`/`end` (0-based half-open, forward contig coordinates), `proteinStart`/`proteinEnd`, `chainScore`, `ungappedChainScore`, `anchorCount`, `parent` (index of the primary region), `subCount`, `windowAligned` and the alignment window `windowStart`/`windowEnd` (forward, half-open). |

## Verification

Index, sketches, anchors, chains, regions, extensions and windows equal the independent transcription `tools/review/oracles/B10/miniprot_index_oracle.py` on 150 simulated genome/protein sets (algorithm document section 6.5).

## Errors

| Code | Message |
|------|---------|
| 1001 | Protein cannot be null |
| 1002 | Protein cannot be empty |
| 1003 | Assembly cannot be null |
