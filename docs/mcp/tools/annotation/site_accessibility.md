# site_accessibility

Estimate miRNA target-site accessibility from local secondary structure.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `site_accessibility` |
| **Method ID** | `MiRnaAnalyzer.CalculateSiteAccessibility` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Probability that the whole target site is unpaired, with the semantics of `RNAplfold -W 80 -L 40 -u <site length>`
(Bernhart, Hofacker & Stadler 2006; the settings TargetScan uses): the Turner-2004 McCaskill partition function is
averaged over every 80-nt window that contains the site, with base pairs limited to a 40-nt span
(`RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities`; ViennaRNA oracle `RNA.pfl_fold_up(seq, u, 80, 40)`).
Higher values indicate a more open, targetable site. RNAplfold cannot report a region longer than its window, so a
site longer than 80 nt uses the canonical whole-sequence McCaskill region probability (no window average, no span limit).

## Core Documentation Reference

- Source: `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs` (`CalculateSiteAccessibility`)
- Algorithm doc: [Target_Site_Prediction.md](../../../algorithms/MiRNA/Target_Site_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mRnaSequence` | string | Yes | mRNA nucleotide sequence |
| `siteStart` | integer | Yes | 0-based inclusive site start |
| `siteEnd` | integer | Yes | 0-based inclusive site end |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `accessibility` | number | probability in [0, 1] that every site nucleotide is unpaired; higher = more accessible |

## Errors

| Code | Message |
|------|---------|
| 1001 | mRNA sequence cannot be null or empty |
| 1001 | Site indices are out of range (ArgumentOutOfRangeException) |

## Examples

### Example 1: Unstructured site

`AUGCUACCUCAAAAAAAAAAAAAAAAA`, site (3, 10): ViennaRNA 2.8 `pfl_fold_up(seq, 8, 80, 40)` = 0.970119.

**Response:**
```json
{ "accessibility": 0.967373 }
```

### Example 2: Site locked in a helix

`GGGGGCUACCUCAGGGGG`, site (5, 12): ViennaRNA 1.283974e-4.

**Response:**
```json
{ "accessibility": 0.000128 }
```

## Performance

- **Time Complexity:** O(W² · L) for the 80-nt window / 40-nt span fold, independent of the mRNA length (only the windows holding the site, plus 2 nt per side, are folded); sites longer than 80 nt: O(n³) in the mRNA length
- **Space Complexity:** O(W · L)

## See Also

- [analyze_target_context](analyze_target_context.md) — AU/context score around a site
- [find_mirna_target_sites](find_mirna_target_sites.md) — canonical target-site search
