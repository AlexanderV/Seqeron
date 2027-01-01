# abyss_fatoagp

ABySS 2.3.7 abyss-fatoagp (abyss-pe goal scaftigs): scaftig FASTA and AGP from scaffolds, equal to the real script.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_fatoagp` |
| **Method ID** | `SequenceAssembler.AbyssFatoAgp` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scaftigs shorter than `minScaftigLength` (`-S`) become `N`, terminal `N` are removed, scaffolds with fewer than `minScaffoldLength` (`-s`) A, C, G, T are left out. Object names are `scaffold<id>`, component names `contig<id>_<n>`, gap rows `N length scaffold yes paired-ends` (always type N, whatever the length). Each record must be a header line and one sequence line, as the script requires. It differs on purpose from `format_agp` of the Chromosome server, which writes AGP 2.1 from caller-given parts with its own rules.

Verified against apt abyss 2.3.7 on 400 generated files (`tools/review/oracles/B10/abyss_goals_real_oracle.py`).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFatoAgp.cs#L33](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFatoAgp.cs#L33)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.22)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Scaffolds, one sequence line per record. |
| `minScaffoldLength` | integer | No | -s (default 200). |
| `minScaftigLength` | integer | No | -S (default 50). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | string | The scaftig FASTA (-f) |
| `agp` | string | The AGP rows |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: null input or a record that does not start with a header line |

## Examples

For the scaffold `>0` of 240 bp, 12 `N`, `ACGTACGTAC`, `nnnnn` and 80 bp, the 10-bp scaftig is masked and the rows are `scaffold0 1 240 1 W contig0_0 1 240 +`, `scaffold0 241 267 2 N 27 scaffold yes paired-ends`, `scaffold0 268 347 3 W contig0_1 1 80 +`.

## Change History

- **B10 P35**: new tool.
