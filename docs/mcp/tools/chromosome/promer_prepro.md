# promer_prepro

Stage 1 of MUMmer 4 promer (prepro -r / -q): every record translated in all six frames (translate.cc esttrans algorithm, IUPAC-aware codon table) and masked: a terminator (X for the reference, O for a query) is appended, in a query every X becomes O, every stop becomes J and a stretch of at most maskLength residues between two stops is overwritten by the mask character. A reference gets one header '>allcontigs <fileName>' and all frames concatenated; a query gets a '>id.frame' record per frame; sequence lines hold 60 characters.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `promer_prepro` |
| **Method ID** | `GenomeAssemblyAnalyzer.FormatPromerPrepro` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Stage 1 of MUMmer 4 promer (prepro -r / -q): every record translated in all six frames (translate.cc esttrans algorithm, IUPAC-aware codon table) and masked: a terminator (X for the reference, O for a query) is appended, in a query every X becomes O, every stop becomes J and a stretch of at most maskLength residues between two stops is overwritten by the mask character. A reference gets one header '>allcontigs <fileName>' and all frames concatenated; a query gets a '>id.frame' record per frame; sequence lines hold 60 characters.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.PromerPrepro.cs#L189](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.PromerPrepro.cs#L189)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.7

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | Sequences (id, DNA). |
| `isReference` | boolean | No | true = reference mode (prepro -r), false = query mode (prepro -q). (default: true) |
| `maskLength` | integer | No | Maximum bookend masking length in amino acids (promer -m; default 8). (default: 8) |
| `fileName` | string | No | File name written in the reference header (default reference). (default: "reference") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The `prepro -r` / `-q` output text. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Mask length must be non-negative; null input |

## References

- [GenomeAssemblyAnalyzer.FormatPromerPrepro](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.PromerPrepro.cs#L189)
- Sources: mummer4 `scripts/promer.pl`, `src/tigr/prepro.cc`, `translate.cc`, `translate.hh`; oracle `promer_prepro_oracle.py` (130 documents).
