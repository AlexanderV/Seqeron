# blastp_significance

Score, bit score and E-value of every HSP of blastp (eight matrices, -comp_based_stats 0-3, search options).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `blastp_significance` |
| **Method ID** | `AlignmentSignificance.BlastpSignificance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Every HSP that NCBI BLAST+ 2.12 `blastp -db -matrix M -evalue E -gapopen G -gapextend X -comp_based_stats 0|1|2|3 [-seg ..] [-soft_masking ..] [-lcase_masking] [-word_size W] [-threshold T] [-window_size N] [-dbsize D] [-searchsp S] [-xdrop_ungap/-xdrop_gap/-xdrop_gap_final X] [-ungapped] [-max_target_seqs N] [-max_hsps N]` reports for one protein query against subject proteins, with the score, bit score and E-value exactly as blastp prints them (byte for byte over the oracle of the installed program: BLOSUM62 comp_based_stats 0-3, BLOSUM45/50/62/80/90 and PAM30/70/250 with the gap costs of the NCBI table, and every option above varied one family at a time). Mode 0 = no adjustment, 1 = scaled matrix, 2 = conditional composition-based adjustment (the blastp default), 3 = unconditional adjustment; modes 1-3 realign every preliminary HSP with the composition-adjusted matrix. -ungapped (mode 0 only, as the program) reports the ungapped HSPs with plain Karlin-Altschul E-values (no sum statistics). Word sizes 6 and 7 use the compressed-alphabet lookup of the program. -searchsp replaces the finite-size correction by the Karlin-Altschul E-value of that search space; -dbsize changes the database length of the statistics only. The default database length is the sum of the subject lengths. Query lowercase letters are masked only with lcaseMasking. Subjects are `id:SEQUENCE` strings.

## Core Documentation Reference

- Source: [AlignmentSignificance.Blast.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/AlignmentSignificance.Blast.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein sequence (lowercase letters are masked when lcaseMasking is true). |
| `subjects` | array | Yes | Subject proteins as `id:SEQUENCE` strings (the database; its length is the sum of their lengths). |
| `compBasedStats` | integer | No | -comp_based_stats: 0 none, 1 scale the matrix, 2 conditional adjustment (default), 3 unconditional adjustment. |
| `eValue` | number | No | -evalue threshold (default 10). |
| `gapOpen` | integer | No | -gapopen (positive BLAST convention, default 11). (default: 11) |
| `gapExtend` | integer | No | -gapextend (positive BLAST convention, default 1). (default: 1) |
| `matrix` | string | No | -matrix: BLOSUM62 (default), BLOSUM45, BLOSUM50, BLOSUM80, BLOSUM90, PAM30, PAM70 or PAM250; the gap costs must be one of the NCBI table of the matrix (unless ungapped). |
| `wordSize` | integer | No | -word_size, 2 to 7 (default 3; 6 and 7 use the compressed-alphabet lookup). |
| `threshold` | integer | No | -threshold: neighbouring-word score (default: 11 for BLOSUM62, 14 BLOSUM45, 12 BLOSUM80, 16 PAM30, 14 PAM70; the program's value of the matrix when omitted). |
| `windowSize` | integer | No | -window_size: two-hit window, 0 = one-hit mode (default: 40 for BLOSUM62, 60 BLOSUM45, 25 BLOSUM80, 15 PAM30, 20 PAM70; the program's value of the matrix when omitted). |
| `xdropUngap` | number | No | -xdrop_ungap in bits (default 7). |
| `xdropGap` | number | No | -xdrop_gap in bits (default 15). |
| `xdropGapFinal` | number | No | -xdrop_gap_final in bits (default 25). |
| `ungapped` | boolean | No | -ungapped: report ungapped HSPs (needs compBasedStats 0). (default: false) |
| `dbSize` | integer | No | -dbsize: database length used for the statistics (0 = the real length). (default: 0) |
| `searchSpace` | integer | No | -searchsp: effective search space (0 = computed by the program's rule). (default: 0) |
| `seg` | string | No | -seg: null or `no` (default) none, `yes` = `12 2.2 2.5`, or `window locut hicut` (e.g. `12 2.2 2.5`). |
| `softMasking` | boolean | No | -soft_masking: masks only hide words from the lookup table (default false = masked query residues become X). |
| `lcaseMasking` | boolean | No | -lcase_masking: mask the lowercase residues of the query. (default: false) |
| `maxTargetSeqs` | integer | No | -max_target_seqs (default 500). |
| `maxHsps` | integer | No | -max_hsps per subject (0 = unlimited, default). (default: 0) |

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
| `matrix` | string | The matrix used |
| `ungapped` | boolean | -ungapped was set |

## Errors

| Code | Message |
|------|---------|
| 1001 | Query is required / a subject is not of the form id:SEQUENCE / no subject |
| 1002 | compBasedStats outside 0-3 / unknown matrix / gap costs without a statistics row of the matrix / seg not no, yes or window locut hicut / -ungapped with compBasedStats 1-3 / word size outside 2-7 |

## Examples

### Example 1: Composition-biased pair

**Input:** `{"query": "VDIRMMVV...", "subjects": ["s1:DTTEDEDE..."], "compBasedStats": 2}`

**Response:** one HSP, score 72 (mode 0: 250), E-value 2.6644e-06, as blastp 2.12.0.

### Example 2: PAM30, unconditional adjustment, gap 14 / 2

**Input:** `{"query": "TKAYNVRK...", "subjects": ["s1:WWTRSAGI..."], "compBasedStats": 3, "eValue": 1, "gapOpen": 14, "gapExtend": 2, "matrix": "PAM30"}`

**Response:** one HSP, query 16-81, subject 13-89, score 165, bit score 82.11, E-value 1.21223e-21, 45 identities, 48 positives, as blastp 2.12.0 (oracle case 1525 of blastp_matrix_oracle).

## See Also

- [local_align_affine](local_align_affine.md)
- [blast_evalue](blast_evalue.md)
