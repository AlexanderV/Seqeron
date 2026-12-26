# predict_sift

SIFT / SIFT 4G score of amino-acid substitutions from an alignment of homologous proteins that the caller supplies.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_sift` |
| **Method ID** | `VariantAnnotator.PredictSift` (profile: `VariantAnnotator.BuildSiftProfile`) |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

SIFT (Ng & Henikoff 2003) as implemented by SIFT 4G (Vaser et al. 2016): position-based sequence weights, a 13-component
Dirichlet-mixture pseudocount with SIFT's rank-matrix epsilon, scores normalised to the most frequent residue of each
position. A score below 0.05 is `Deleterious`. The homolog search is **not** performed: the alignment of homologs to the
query must be supplied (the `.aligned.fasta` of sift4g, or the output of any search/aligner, insertions relative to the
query removed). `medianSequenceInformation` is sift4g's median conservation of the sequences covering the position
(small = diverse alignment); `referenceResidueWarning` is sift4g's "not allowed" warning.

## Core Documentation Reference

- Source: [VariantAnnotator.Sift.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.Sift.cs)
- Algorithm: [SIFT.md](../../../algorithms/Variants/SIFT.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein, the 20 standard amino acids |
| `homologs` | string[] | Yes | Homologs aligned to the query (same length; `-` / `X` = gap), closest first; at most 399 used |
| `substitutions` | string[] | Yes | Reference residue, 1-based position, alternate residue (`K2S`) |
| `maxSequenceIdentity` | number | No | Drop homologs at least this % identical to the query (default 100) |
| `medianThreshold` | number | No | Add homologs only until the median conservation is at most this (sift4g 2.75, SIFT 3.0); default: all |

## Output

`{ totalSequences, predictions[] { substitution, position, score, prediction, medianSequenceInformation, sequencesAtPosition, totalSequences, referenceResidueWarning } }`

## Errors

Invalid query, a homolog of a different length, a malformed substitution or one whose reference residue differs from the query.
