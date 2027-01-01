# blast_evalue

NCBI BLAST statistics of a gapped BLOSUM62 protein alignment score (blast_stat.c): the tabulated Karlin-Altschul parameters lambda, K, H, alpha, beta for the gap costs (BLAST+ default 11/1: 0.267, 0.041, 0.14, 1.9, -30), the bit score (lambda*S - ln K)/ln 2, the BLAST length adjustment and the E-value K*m'*n'*exp(-lambda*S) with effective lengths m' = m - l, n' = max(n - N*l, 1). With subjectLength also the BLAST+ 2.x Spouge finite-size-corrected E-value (BLAST_SpougeStoE) scaled to the database by databaseLength/subjectLength (translated subjects: databaseLength = nucleotides / 3, subjectLength = translated frame length). Gap costs outside the NCBI table are rejected.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `blast_evalue` |
| **Method ID** | `BlastStatistics.SpougeEValue` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

NCBI BLAST statistics of a gapped BLOSUM62 protein alignment score (blast_stat.c): the tabulated Karlin-Altschul parameters lambda, K, H, alpha, beta for the gap costs (BLAST+ default 11/1: 0.267, 0.041, 0.14, 1.9, -30), the bit score (lambda*S - ln K)/ln 2, the BLAST length adjustment and the E-value K*m'*n'*exp(-lambda*S) with effective lengths m' = m - l, n' = max(n - N*l, 1). With subjectLength also the BLAST+ 2.x Spouge finite-size-corrected E-value (BLAST_SpougeStoE) scaled to the database by databaseLength/subjectLength (translated subjects: databaseLength = nucleotides / 3, subjectLength = translated frame length). Gap costs outside the NCBI table are rejected.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BlastStatistics.cs#L205](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BlastStatistics.cs#L205)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rawScore` | number | Yes | Raw alignment score S. |
| `queryLength` | integer | Yes | Query length m in residues (>= 1). |
| `databaseLength` | integer | Yes | Total database length n in residues (>= 1). |
| `databaseSequences` | integer | No | Number of database sequences N (>= 1, default 1). |
| `subjectLength` | integer | No | Length of the subject (translated frame) for the Spouge E-value; omitted = no Spouge E-value. |
| `gapOpen` | integer | No | Gap existence cost (default 11). |
| `gapExtend` | integer | No | Gap extension cost (default 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lambda` | number | Karlin-Altschul lambda. |
| `k` | number | Karlin-Altschul K. |
| `h` | number | Relative entropy H. |
| `alpha` | number | Length-adjustment alpha. |
| `beta` | number | Length-adjustment beta. |
| `bitScore` | number | (lambda S - ln K) / ln 2. |
| `lengthAdjustment` | integer | BLAST expected-HSP-length edge correction. |
| `eValue` | number | K m' n' exp(-lambda S). |
| `spougeEValue` | number | BLAST+ 2.x Spouge finite-size E-value; null without subjectLength. |

## Errors

| Code | Message |
|------|---------|
| 4001 | queryLength, databaseLength, databaseSequences or subjectLength < 1 |
| 4002 | gap costs not in the NCBI BLOSUM62 table |

## Examples

### Example 1: Default 11/1 parameters, raw score 100

**Tool Call:**
```json
{
  "tool": "blast_evalue",
  "arguments": {"rawScore": 100, "queryLength": 300, "databaseLength": 1000000, "databaseSequences": 1000}
}
```

**Response:**
```json
{
  "lambda": 0.267,
  "k": 0.041,
  "h": 0.14,
  "alpha": 1.9,
  "beta": -30,
  "bitScore": 43.12818987177933,
  "lengthAdjustment": 83,
  "eValue": 2.0699042651158297e-05
}
```

## References

- NCBI BLAST+ blast_stat.c (blosum62_values, BLAST_ComputeLengthAdjustment, BLAST_SpougeStoE).
- Altschul et al. (1997) Nucleic Acids Res 25:3389; Spouge JL (1999) finite-size correction.
