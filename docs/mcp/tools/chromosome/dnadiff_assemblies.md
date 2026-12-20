# dnadiff_assemblies

MUMmer 4 `dnadiff` statistics of a query assembly against a reference.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `dnadiff_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.Dnadiff` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the nucmer pipeline ([nucmer_align_assemblies](nucmer_align_assemblies.md)), filters the alignments 1-to-1 and M-to-M
([delta_filter_alignments](delta_filter_alignments.md) `-1` / `-m`) and reproduces the `dnadiff.pl` `.report` accounting:
`TotalSeqs`/`AlignedSeqs`, `TotalBases`/`AlignedBases` (aligned record lengths minus the positive show-diff feature lengths except DUP),
`[Alignments]` count / total length / average length / weighted `AvgIdentity` (show-coords identity, two decimals),
`[Feature Estimates]` Breakpoints, Relocations (JMP), Translocations (SEQ), Inversions (INV), Insertions and TandemIns (show-diff -r/-q),
and `[SNPs]` TotalSNPs / TotalIndels with per-base-pair counts and the good ones (buffer >= 20; show-snps `-rlTHC`). The show-diff feature
rows (`BRK`, `GAP`, `DUP`, `JMP`, `INV`, `SEQ`) and the unaligned records are returned as well. `variantCounts` keys are reference+query
symbols (`AG`; `A.` = reference base missing in the query, `.T` = extra query base). With `reportText` the `.report` text itself is returned too (`FormatDnadiffReport`: the `%-15s %20s %20s` / `%10d(%.4f%%)` / `%20.4f` layout of `MakeReport`).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.Dnadiff.cs#L324](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Dnadiff.cs#L324)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Reference sequences `{ id, sequence }`. |
| `assembly2` | array | Yes | Query sequences. |
| `minMatch` | integer | No | nucmer `-l` (default 20). |
| `minCluster` | integer | No | nucmer `-c` (default 65). |
| `maxGap` | integer | No | nucmer `-g` (default 90). |
| `goodVariantBuffer` | integer | No | dnadiff `SNPBuff` (default 20). |
| `reportText` | boolean | No | Also return the text of dnadiff's `.report` file in `reportText` (MakeReport layout of dnadiff.pl; SNP/indel pair rows in the fixed order of the script's hash literal, Perl's own order is undefined). (default: false) |
| `referenceName` | string | No | First word of the delta header line of the report text (default `reference`). |
| `queryName` | string | No | Second word of the delta header line (default `query`). |
| `mummer323Format` | boolean | No | Report text only: MUMmer 3.23 dnadiff layout (two decimals for every average and percentage instead of four; default false). |

## Output Schema

See `dnadiff_assemblies.mcp.json` (`oneToOne`, `manyToMany`, `reference`, `query`, `variantCounts`, `referenceFeatures`, ...).

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly 1 cannot be null |
| 1002 | Assembly 2 cannot be null |
| 1003 | minMatch and minCluster must be positive |
| 1004 | maxGap must be non-negative |
| 1005 | goodVariantBuffer must be non-negative |

## Example

A 3000-bp reference and a query with one substituted base: `totalSnps = 1`, `totalGoodSnps = 1`, `totalIndels = 0`, both aligned fractions 100 %.

## References

- [GenomeAssemblyAnalyzer.Dnadiff](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Dnadiff.cs#L324)
- Marcais G et al. 2018, PLoS Comput Biol 14:e1005944 (MUMmer4); mummer4/mummer `scripts/dnadiff.pl`, `src/tigr/show-coords.cc`, `show-snps.cc`, `show-diff.cc`.
