# abyss_sealer

ABySS 2.3.7 abyss-sealer: closes scaffold gaps with reads by a Konnector path search on a Bloom filter de Bruijn graph, equal to the real binary.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_sealer` |
| **Method ID** | `SequenceAssembler.AbyssSealer` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The two scaftig ends next to a gap (up to `flankLength` bases) are treated as a read pair (the right one reverse complemented). In the de Bruijn graph of a cascading two-level Bloom filter of the reads (a k-mer must occur twice; one hash function, `CityHash64WithSeed` of the packed canonical k-mer), each end gives a start k-mer (the k-mer nearest the gap that begins a run of 3), and a constrained bidirectional breadth-first search connects them (path length limited by `maxGapLength + 2 flankLength`; cost, branch, path-count, cycle and memory limits). One path closes the gap; several are replaced by their `alignGlobal` consensus (ambiguity codes, lower case where a path has a gap). The k-mer sizes are tried in order on the gaps still open. All files of the binary are returned as text.

Behaviour of the binary that is kept: lower-case ends of reads and scaffolds are trimmed unless `trimMasked` is false (the help text says otherwise); scaffolds with a CASAVA comment `1:Y:...` are dropped; `maxFlankMismatches` changes only the counters, the gap is closed anyway; two gaps of one scaffold with identical flanks share one entry. `-P nolimit` and `-n` make the binary abort with `std::bad_alloc` (the limit is the bucket count of a hash set), so `maxPaths` is a number (0-100000). A Bloom filter below 2000 bytes makes the binary divide by zero; the tool rejects it. The tool computes the `-j1` result; with more threads only the order of the lines of the gap and trace files changes.

Verified against apt abyss 2.3.7: scaffolds, merged gaps, log, both flank files, gap file and search trace (search cost, nodes, depths, memory estimate) equal on 1300 generated runs, and the `abyss-bloom build -t konnector` files byte for byte (`tools/review/oracles/B10/abyss_sealer_real_oracle.py`).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssSealer.cs#L807](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssSealer.cs#L807)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.21)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `scaffoldFasta` | string | Yes | -S: scaffolds in FASTA format. |
| `reads` | array<string> | Yes | The reads of all read files (empty when bloomFiltersBase64 covers every k). |
| `bloomSize` | string | No | -b: Bloom filter size in bytes such as 500M (at least 2000 bytes). Needed unless bloomFiltersBase64 covers every k. |
| `kmerSizes` | array<integer> | No | -k: k-mer sizes in the order tried (default 90,80,70,60,50,40,30). |
| `quality` | array<string> | No | FASTQ quality strings of the reads. |
| `flankLength` | integer | No | -L (default 100). |
| `maxGapLength` | integer | No | -G (default 800). |
| `maxPaths` | integer | No | -P (0-100000, default 2). |
| `maxCost` | integer | No | -C (default 100000; null = nolimit). |
| `maxBranches` | integer | No | -B (default nolimit). |
| `maxMismatches` | integer | No | -M (default nolimit). |
| `maxFlankMismatches` | integer | No | -m (default nolimit; counters only). |
| `fixErrors` | boolean | No | -e. |
| `mask` | boolean | No | --mask. |
| `lower` | boolean | No | --lower. |
| `trimMasked` | boolean | No | --trim-masked (default true). |
| `trimQuality` | integer | No | -q (default 0). |
| `illuminaQuality` | boolean | No | --illumina-quality. |
| `minFrag` | integer | No | -f (default 0). |
| `searchMemory` | string | No | -s (default 500M). |
| `bloomFiltersBase64` | array<string> | No | -i: abyss-bloom build files, base64, for the first k-mer sizes in order. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scaffolds` | string | PREFIX_scaffold.fa |
| `merged` | string | PREFIX_merged.fa: one record per closed gap, id scaffold_position_newgaplength |
| `log` | string | PREFIX_log.txt |
| `flanks1` | string | PREFIX_flanks_1.fa |
| `flanks2` | string | PREFIX_flanks_2.fa |
| `gaps` | string | The -g file |
| `trace` | string | The -t file: one line per gap and k |
| `gapsFound` | integer | Gaps in the scaffolds |
| `gapsClosed` | integer | Gaps closed |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: null input, missing -b or -k, Bloom filter or limit out of range, unreadable scaffold FASTA or filter file |

## Examples

A random 64-bp sequence with bases 29-36 turned into `N`, and its 20-bp substrings starting at every second position (each twice) as reads, with `bloomSize` "4k", `kmerSizes` [9] and `flankLength` 20: the gap is closed with the original eight bases, as by `abyss-sealer -b4k -k9 -L20` (`_merged.fa` record `s_28_8`).

## Change History

- **B10 P35**: new tool.
