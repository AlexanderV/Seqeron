# predict_signal_peptide

von Heijne signal-peptide cleavage-site prediction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_signal_peptide` |
| **Method ID** | `ProteinMotifFinder.PredictSignalPeptide` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Predicts the **signal-peptide cleavage site** using the von Heijne (1986)
weight-matrix method, as implemented by EMBOSS `sigcleave`. Returns the best-scoring
cleavage site (1-based mature-peptide start), the weight-matrix score, the signal
sequence, the scoring window, and whether the site is a likely signal
peptide. A separate prokaryotic weight matrix is used when `prokaryote` is true.

By default the whole chain is scanned, as `sigcleave` does, so the best site can lie in a
transmembrane or other hydrophobic segment far from the N-terminus. **To decide whether a
protein has a signal peptide, set `searchLength` to 40**, the range of the original paper.
With the eukaryotic matrix and threshold 3.5, 95 % of 741 human signal peptides are accepted
and 6 % of 488 cytosolic human proteins are false positives; a whole-chain scan gives 98 % and 55 %.
For bacterial proteins use `prokaryote: true` with `minWeight: 7.5` (the PSORT threshold).
`searchLength: 40` with `originalZeroCounts: true` is exactly the procedure of the 1986 paper.

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1060](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1060)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `prokaryote` | boolean | No | Use the prokaryotic matrix (default false) |
| `minWeight` | number | No | Threshold for `isLikelySignalPeptide` (default 3.5) |
| `searchLength` | integer | No | Last position that may be the first mature residue, ≥ 1; 40 = von Heijne (1986). Default: whole chain |
| `originalZeroCounts` | boolean | No | Replacement of a zero count at positions −3 and −1: false (default) = 1e-10 (von Heijne 1987, `sigcleave`), true = 1/N with N aligned sequences (von Heijne 1986) |
| `truncatedWindows` | boolean | No | Also score sites with fewer than 13 upstream residues, exactly as `sigcleave` 6.6.0 does (default false). Only to reproduce its report: residue 1 is scored as position −13, so these values do not measure a cleavage site |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `found` | boolean | Whether a site could be scored (≥ 15 residues and `searchLength` ≥ 14, or `truncatedWindows`) |
| `cleavagePosition` | integer | 1-based mature-peptide start |
| `score` | number | von Heijne weight-matrix score |
| `signalSequence` | string | Predicted signal peptide (residues before the mature start) |
| `windowSequence` | string | Scoring window, positions −13..+2 (14 residues when the site is the last residue, fewer for a site that only `truncatedWindows` admits) |
| `isLikelySignalPeptide` | boolean | Whether the site passes the likelihood threshold |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | `searchLength` must be at least 1 |
| 1003 | `minWeight` must be a number (NaN is rejected) |

## Examples

### Example 1: ACH2_DROME (EMBOSS sigcleave reference)

**User Prompt:**
> Predict the signal peptide of the ACH2_DROME precursor.

**Expected Tool Call:**
```json
{
  "tool": "predict_signal_peptide",
  "arguments": { "proteinSequence": "MAPGCCTTRPRPIALLAHIWRHCKPLCLLLVLLLLCETVQANP…" }
}
```

**Response:**
```json
{ "found": true, "cleavagePosition": 42, "score": 13.7390400704164, "windowSequence": "LLVLLLLCETVQANP", "isLikelySignalPeptide": true }
```
EMBOSS sigcleave reports maximum score 13.739 with the mature peptide starting at
residue 42.

### Example 2: Short hydrophobic N-terminus

**User Prompt:**
> Predict a signal peptide for "AAAAAAAAAAAAGAN".

**Expected Tool Call:**
```json
{
  "tool": "predict_signal_peptide",
  "arguments": { "proteinSequence": "AAAAAAAAAAAAGAN" }
}
```

**Response (fields):**
```json
{ "found": true }
```

## Performance

- **Time Complexity:** O(n) over cleavage-site windows.
- **Space Complexity:** O(n) (one score per site).

## See Also

- [find_signal_peptide_cleavage_sites](find_signal_peptide_cleavage_sites.md) — all sites above the threshold
- [predict_transmembrane_helices](predict_transmembrane_helices.md) — hydropathy-based TM prediction
- [hydrophobicity_profile](hydrophobicity_profile.md) — Kyte-Doolittle profile
