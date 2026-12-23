# predict_functions

Predict functional annotations for proteins.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `predict_functions` |
| **Method ID** | `MetagenomicsAnalyzer.PredictFunctions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Two search modes; supply exactly one database.

- `functionDatabase` (motifs): every motif contained (case-insensitively) in the protein is a hit scored
  with its BLOSUM62 self-score S (hits with S <= 0 are ignored): bit score `(λ·S − ln K)/ln 2`, E-value
  `K·m·n·e^(−λ·S)` with λ = 0.3176, K = 0.134, m = protein length and n = total length of all motifs.
- `referenceProteins`: optimal local alignment (BLOSUM62, gap 11/1) against every reference; E-value and
  bit score as BLAST+ `blastp -comp_based_stats 0 -seg no` (λ = 0.267, K = 0.041, Spouge finite-size
  correction). Composition-based statistics (the `blastp` default) and SEG masking are not applied.

The hit with the lowest E-value is transferred with its function, pathway, KO and COG category
(empty when the database entry has none).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1251](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1251)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteins` | ProteinInput[] | Yes | `{ geneId, proteinSequence }` entries. |
| `functionDatabase` | FunctionDatabaseEntry[] | One of the two | `{ motif, function, pathway, ko, cogCategory? }` entries. |
| `referenceProteins` | FunctionalReference[] | One of the two | `{ id, sequence, function, pathway, ko, cogCategory? }` entries. |
| `maxEValue` | number | No (10) | E-value threshold of the `referenceProteins` search. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[].geneId` | string | Gene id. |
| `items[].function` / `.pathway` / `.koNumber` | string | Transferred annotation. |
| `items[].cogCategory` | string | COG category of the database entry (may be empty). |
| `items[].eValue` | number | BLAST E-value of the best hit. |
| `items[].bitScore` | number | BLAST bit score of the best hit. |

## Errors

| Code | Message |
|------|---------|
| 1003 | A required argument is null (`ArgumentNullException`). |
| 1001 | Neither or both databases supplied, duplicate motif, or `maxEValue` not positive. |

## Example

**User Prompt:**
> Annotate protein `WWW` against a database containing motif `WWW` = tryptophanase.

**Response:**
```json
{ "items": [ { "geneId": "g1", "function": "tryptophanase", "pathway": "Amino acid metabolism", "koNumber": "K01667", "bitScore": 18.0202932787533, "eValue": 3.3852730346546e-05 } ] }
```

## References

- [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs) — `PredictFunctions`
- Altschul S.F. et al. (1990) J. Mol. Biol. 215:403 (BLAST); NCBI BLOSUM62.

## See Also

- [functional_diversity](functional_diversity.md)
- [find_resistance_genes](find_resistance_genes.md)
