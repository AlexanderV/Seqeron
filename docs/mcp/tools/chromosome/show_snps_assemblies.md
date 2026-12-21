# show_snps_assemblies

MUMmer 4 `show-snps`: SNPs and indels of the nucmer alignments of a query assembly to a reference.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `show_snps_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.ShowSnps` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Decodes the delta-encoded nucmer alignments ([nucmer_align_assemblies](nucmer_align_assemblies.md), or supplied `alignments`) into per-base
records exactly as `show-snps` does (`FindSNPs`, `CheckSNPs`, `PrintHuman`, `PrintTabular`): a delta of +d is d-1 aligned columns followed by a
reference base without query partner (query column `.`), -d an extra query base (reference column `.`); IUPAC-compatible differences and the
N/X wildcards are no SNP. Each record has [P1]/[P2] positions (forward-strand coordinates), the reference/query symbols, [BUFF] (distance to the
nearest neighbouring record or alignment end in the sorted sequence: reference by default, query with `sortByQuery`), [DIST] (distance to the
nearest sequence end), the [R]/[Q] counters of other alignments covering the position, the frames (1 / -1) and, with `context`, the surrounding
symbols (`-` beyond a sequence end). Flags: `-C` `omitAmbiguous`, `-I` `omitIndels`, `-q` `sortByQuery`, `-x` `context`, `-l` `showLength`,
`-T` `tabular`, `-H` `noHeader`. The final order of equal records (same positions in two alignments) is the libstdc++ `std::sort` order of the binary. With `deltaText` of a PROMER delta the records are amino acid differences (F1871). QUAST 4.6.3 reads this output (`show-snps -S -T -H`); `dnadiff_assemblies` uses `-rlTHC`.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.QuastSnps.cs#L106](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.QuastSnps.cs#L106)
- Algorithm: [Assembly_Comparison.md](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.6

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Reference sequences `{ id, sequence }`. |
| `assembly2` | array | Yes | Query sequences. |
| `alignments` | array | No | nucmer alignment records (as returned by `nucmer_align_assemblies` / `delta_filter_alignments`); omitted = computed. |
| `omitAmbiguous` | boolean | No | `-C`: only SNPs with [R] = [Q] = 0; no [R]/[Q] columns. |
| `omitIndels` | boolean | No | `-I`. |
| `sortByQuery` | boolean | No | `-q` (default sorts by reference as `-r`). |
| `context` | integer | No | `-x` (default 0). |
| `showLength` | boolean | No | `-l`. |
| `tabular` | boolean | No | `-T`. |
| `noHeader` | boolean | No | `-H`. |
| `minMatch`, `minCluster`, `maxGap` | integer | No | nucmer `-l` (20), `-c` (65), `-g` (90) when alignments are computed. |
| `deltaText` | string | No | Delta file text (NUCMER or PROMER, e.g. the delta of `nucmer_align_assemblies` / `promer_align_assemblies`): the alignments are read from it (`alignments`, `minMatch`, `minCluster`, `maxGap` are ignored) and the text header carries its two paths. A PROMER delta reports the amino acid substitutions of the translated frames: [P1] / [P2] are the nucleotide positions of the codon start, [SUB] the amino acids, [FRM] 1..3 / -1..-3, no IUPAC rule (equal to the MUMmer 3.23 `show-snps` on 2640 real promer runs). |

## Output Schema

`snps[]` (`reference`, `query`, `referencePosition`, `referenceBase`, `queryBase`, `queryPosition`, `buffer`, `distance`, `conflictReference`, `conflictQuery`, `referenceLength`, `queryLength`, `contextReference`, `contextQuery`, `frameReference`, `frameQuery`, `isIndel`, `isInsertion`, `isDeletion`) and `text` (the `show-snps` output for the flags).

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly 1 cannot be null / Assembly 2 cannot be null |
| 1002 | context must be non-negative / minMatch and minCluster must be positive / maxGap must be non-negative |

## Example

A 2500-bp reference and a query with one substituted base and three deleted bases: one record `C T` plus three deletion records (`A .`...).

## References

1. Marcais G et al. 2018. MUMmer4. PLoS Comput Biol 14(1):e1005944; `src/tigr/show-snps.cc`, `src/tigr/delta.cc`, `include/mummer/delta.hh`.
