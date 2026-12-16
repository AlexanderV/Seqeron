# blastp_significance

Score, bit score and E-value of every HSP of blastp under -comp_based_stats 0-3.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `blastp_significance` |
| **Method ID** | `AlignmentSignificance.BlastpSignificance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Every HSP that NCBI BLAST+ 2.12 `blastp -db -seg no -soft_masking false -evalue E -gapopen G -gapextend X -comp_based_stats 0|1|2|3` reports for one protein query against subject proteins (BLOSUM62), with the score, bit score and E-value exactly as blastp prints them (byte for byte over 1 280 pair/mode oracle cases). Mode 0 = no adjustment (the E-value of local_align_affine significance=true), 1 = scaled matrix, 2 = conditional composition-based adjustment (the blastp default), 3 = unconditional adjustment; modes 1-3 realign every preliminary HSP with the composition-adjusted matrix, so the score changes for compositionally biased pairs. The database length is the sum of the subject lengths. Gap costs: BLOSUM62 existence 11/10/9/12/13 with extension 1, or 11/10/9/8/7/6 with extension 2. Subjects are `id:SEQUENCE` strings.

## Core Documentation Reference

- Source: [AlignmentSignificance.Blast.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/AlignmentSignificance.Blast.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein sequence. |
| `subjects` | array | Yes | Subject proteins as `id:SEQUENCE` strings (the database; its length is the sum of their lengths). |
| `compBasedStats` | integer | No | -comp_based_stats: 0 none, 1 scale the matrix, 2 conditional adjustment (default), 3 unconditional adjustment. |
| `eValue` | number | No | -evalue threshold (default 10). |
| `gapOpen` | integer | No | -gapopen (positive BLAST convention, default 11). (default: 11) |
| `gapExtend` | integer | No | -gapextend (positive BLAST convention, default 1). (default: 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hsps` | array | The HSPs in the order blastp prints them (subjects by best E-value): subjectId, 1-based query / subject coordinates, score, bitScore, eValue, identities, positives, columns |
| `count` | integer | Number of HSPs |
| `compositionBasedStatistics` | integer | The mode used |
| `eValueThreshold` | number | -evalue |
| `gapOpen` | integer | -gapopen |
| `gapExtend` | integer | -gapextend |
| `databaseLength` | integer | Sum of the subject lengths |

## Errors

| Code | Message |
|------|---------|
| 1001 | Query is required / a subject is not of the form id:SEQUENCE / no subject |
| 1002 | compBasedStats outside 0-3 / gap costs without a BLOSUM62 statistics row |

## Examples

### Example 1: Composition-biased pair

**Input:** `{"query": "VDIRMMVV...", "subjects": ["s1:DTTEDEDE..."], "compBasedStats": 2}`

**Response:** one HSP, score 72 (mode 0: 250), E-value 2.6644e-06, as blastp 2.12.0.

## See Also

- [local_align_affine](local_align_affine.md)
- [blast_evalue](blast_evalue.md)
