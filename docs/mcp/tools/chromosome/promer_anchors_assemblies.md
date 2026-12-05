# promer_anchors_assemblies

The protein mummer run of MUMmer 4 promer: maximal exact matches of at least minMatch amino acids between the masked six-frame translation of assembly 1 (reference, all frames of all records concatenated; 1-based start in that text) and every frame of assembly 2 (query, frame 1..6, 4..6 = reverse strand; 1-based start in the masked frame). Match types: unique in the reference (--mumreference, default), unique in both (--mum) or all maximal matches (--maxmatch).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `promer_anchors_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindPromerAnchors` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The protein mummer run of MUMmer 4 promer: maximal exact matches of at least minMatch amino acids between the masked six-frame translation of assembly 1 (reference, all frames of all records concatenated; 1-based start in that text) and every frame of assembly 2 (query, frame 1..6, 4..6 = reverse strand; 1-based start in the masked frame). Match types: unique in the reference (--mumreference, default), unique in both (--mum) or all maximal matches (--maxmatch).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L117](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L117)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.7

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Assembly 1 sequences (reference). |
| `assembly2` | array | Yes | Assembly 2 sequences (query). |
| `minMatch` | integer | No | Minimum length of a single match in amino acids (promer -l; default 6; at least 2). (default: 6) |
| `maskLength` | integer | No | Maximum bookend masking length in amino acids (promer -m; default 8). (default: 8) |
| `uniqueInBoth` | boolean | No | Anchors unique in both the reference and the query frame (promer --mum). (default: false) |
| `maxMatch` | boolean | No | All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ query, queryFrame, referenceStart, queryStart, length }`: matches of the protein mummer run. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value, duplicate or empty record id, or an invalid option combination such as maxMatch with uniqueInBoth); the message names the parameter |

## References

- [GenomeAssemblyAnalyzer.FindPromerAnchors](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L117)
- Sources: mummer4 `src/essaMEM/mummer.cpp`, `fasta.cpp`, `include/mummer/sparseSA.hpp`; oracle `promer_oracle.py` (match definitions of `nucmer_anchor_oracle.py`).
