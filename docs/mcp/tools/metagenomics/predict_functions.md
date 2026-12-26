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
- `referenceProteins`: `blastp` search of the references (BLOSUM62, gap 11/1, two-hit seeding, X-drop extensions,
  composition-based statistics mode 2, no SEG — the BLAST+ defaults; E-value over the database length with the
  Spouge finite-size correction). As `blastp`, it may report nothing for very short peptides or weak similarities.

The hit with the lowest E-value is transferred with its function, pathway, KO and COG category
(empty when the database entry has none).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1525](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1525)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteins` | ProteinInput[] | Yes | `{ geneId, proteinSequence }` entries. |
| `functionDatabase` | FunctionDatabaseEntry[] | One of the two | `{ motif, function, pathway, ko, cogCategory? }` entries. |
| `referenceProteins` | FunctionalReference[] | One of the two | `{ id, sequence, function, pathway, ko, cogCategory? }` entries. |
| `maxEValue` | number | No (10) | E-value threshold of the `referenceProteins` search. |
| `compositionBasedStatistics` | integer | No (2) | `referenceProteins`: `blastp -comp_based_stats` 0-3. |
| `segFilterQuery` | boolean | No (false) | `referenceProteins`: `blastp -seg yes`. |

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
| 1001 | Neither or both databases supplied, duplicate motif, `maxEValue` not positive, or `compositionBasedStatistics` outside 0-3. |

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `maxEValue`, `compositionBasedStatistics` or `segFilterQuery` without `referenceProteins`.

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
