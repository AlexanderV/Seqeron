# protein_local_align

Exhaustive local protein alignment (Smith-Waterman-Gotoh) with the NCBI BLOSUM62 matrix and BLAST's affine gap model (a gap of k residues costs gapOpen + k*gapExtend; BLAST existence 11 / extension 1 = 12 for one residue). Returns the best local alignment: raw score, 0-based inclusive coordinates in query and subject, identities, positives and alignment columns.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `protein_local_align` |
| **Method ID** | `ProteinAligner.LocalAlignAffine` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Exhaustive local protein alignment (Smith-Waterman-Gotoh) with the NCBI BLOSUM62 matrix and BLAST's affine gap model (a gap of k residues costs gapOpen + k*gapExtend; BLAST existence 11 / extension 1 = 12 for one residue). Returns the best local alignment: raw score, 0-based inclusive coordinates in query and subject, identities, positives and alignment columns.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/ProteinAligner.cs#L90](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/ProteinAligner.cs#L90)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein (amino-acid letters). |
| `subject` | string | Yes | Subject protein. |
| `gapOpen` | integer | No | Gap existence cost (default 11, BLAST+ BLOSUM62). |
| `gapExtend` | integer | No | Gap extension cost per gap residue (default 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | integer | Raw alignment score. |
| `queryStart` | integer | 0-based start in the query. |
| `queryEnd` | integer | 0-based inclusive end in the query. |
| `subjectStart` | integer | 0-based start in the subject. |
| `subjectEnd` | integer | 0-based inclusive end in the subject. |
| `identities` | integer | Identical aligned residue pairs. |
| `positives` | integer | Aligned pairs with a positive BLOSUM62 score. |
| `columns` | integer | Alignment columns including gap columns. |
| `identity` | number | identities / columns. |

## Errors

| Code | Message |
|------|---------|
| 4001 | query or subject is null |
| 4002 | a gap cost is negative |

## Examples

### Example 1: Self alignment of tryptophans

**Tool Call:**
```json
{"tool": "protein_local_align", "arguments": {"query": "WWWW", "subject": "WWWW"}}
```

**Response:**
```json
{
  "score": 44,
  "queryStart": 0,
  "queryEnd": 3,
  "subjectStart": 0,
  "subjectEnd": 3,
  "identities": 4,
  "positives": 4,
  "columns": 4,
  "identity": 1
}
```

## References

- Gotoh O (1982) J Mol Biol 162:705; Smith & Waterman (1981) J Mol Biol 147:195.
- NCBI BLAST+ BLOSUM62 (blast_stat.c), affine gap cost = existence + k * extension.
