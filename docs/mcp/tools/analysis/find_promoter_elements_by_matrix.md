# find_promoter_elements_by_matrix

Promoter elements by Bucher (1990) weight matrices (JASPAR POLII at a false-positive rate, or Bucher's native weights and cut-offs from EPD).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_promoter_elements_by_matrix` |
| **Method ID** | `MotifFinder.FindPromoterElementsByMatrix` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scans a DNA sequence with the four Bucher (1990) promoter count matrices from the JASPAR POLII collection — TATA box (POL012.1), cap signal / Inr (POL002.1), CCAAT box (POL004.1), GC box (POL003.1) — converted to log2-odds PWMs with JASPAR pseudocounts. Each matrix is scanned at the score threshold whose background false-positive rate is `falsePositiveRate` (Biopython `threshold_fpr`, precision 1000). With `bothStrands` the orientation-independent CCAAT and GC boxes are also scanned on the minus strand; TATA and cap are strand-specific. Order: matrix order, then position, `+` before `-`. With `cutoff` = "native" the scan instead uses Bucher's own weight matrices on their native natural-log scale and his optimised cut-offs as published on the EPD promoter-element pages (TATA −8.16, cap −3.75, CCAAT −4.54, GC −4.90; `MotifFinder.FindPromoterElementsByNativeCutoff`): every window with score ≥ the cut-off is a hit (the EPD SSA FindM "all matches" rule) and `score` / `threshold` are on the native scale; an optional `transcriptionStartSite` (0-based index of the +1 nucleotide) keeps only hits in EPD's preferred region (TATA position 0 in −36…−20, cap +1…+5, CCAAT whole motif in −212…−57, GC position 0 in −164…+1; EPD coordinates, TSS = +1, no 0).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Analysis/MotifFinder.PromoterMatrices.cs#L89](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/MotifFinder.PromoterMatrices.cs#L89)
- Native cut-offs: [Seqeron.Genomics.Analysis/MotifFinder.BucherNative.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/MotifFinder.BucherNative.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | DNA sequence |
| `falsePositiveRate` | number | No | Background false-positive rate per window and strand in [0,1] (default 0.001; cutoff `fpr` only) |
| `bothStrands` | boolean | No | Scan CCAAT / GC boxes on both strands (default true) |
| `cutoff` | string | No | `fpr` (default): JASPAR log2-odds at the false-positive rate; `native`: Bucher's native weights and optimised cut-offs (EPD) |
| `transcriptionStartSite` | integer | No | 0-based index of the TSS (+1 nucleotide); `native` only — keep hits in EPD's preferred region |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Hits `{name, matrixId, position, strand, sequence, score, threshold}`; position = 0-based forward window start; for `native`, score and threshold are on Bucher's natural-log weight scale |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Invalid DNA sequence |
| 1002 | falsePositiveRate must be in [0, 1] |
| 1001 | cutoff must be "fpr" or "native" |
| 1001 | transcriptionStartSite requires cutoff "native" |

## Examples

### Example 1: Synthetic promoter, FPR 1e-3

**User Prompt:**
> Find TATA / Inr / CCAAT / GC boxes in this promoter.

**Tool Call:**
```json
{
  "tool": "find_promoter_elements_by_matrix",
  "arguments": {
    "sequence": "GGGGCTATAAAAGGGGGTGGGGGCGCGTTCGTCCTCACTCTCTTCCGCATCGCTGTCTGCGAGGGCCAGCCAATCAGCGCCCCGCCCATTGGCTGGGCGGAGCC",
    "falsePositiveRate": 0.001
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "name": "TATA Box",
      "matrixId": "POL012.1",
      "position": 4,
      "strand": "+",
      "sequence": "CTATAAAAGGGGGTG",
      "score": 14.674918491724616,
      "threshold": 7.042753822501211
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 34,
      "strand": "+",
      "sequence": "TCACTCTC",
      "score": 6.793403307766336,
      "threshold": 6.115969817666912
    },
    {
      "name": "CCAAT Box",
      "matrixId": "POL004.1",
      "position": 64,
      "strand": "+",
      "sequence": "GCCAGCCAATCA",
      "score": 12.077281742271637,
      "threshold": 7.094645943646782
    },
    {
      "name": "CCAAT Box",
      "matrixId": "POL004.1",
      "position": 85,
      "strand": "-",
      "sequence": "CCCAGCCAATGG",
      "score": 12.315014473276278,
      "threshold": 7.094645943646782
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 11,
      "strand": "+",
      "sequence": "AGGGGGTGGGGGCG",
      "score": 13.369436367257704,
      "threshold": 6.836719879834334
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 17,
      "strand": "+",
      "sequence": "TGGGGGCGCGTTCG",
      "score": 8.659268694378223,
      "threshold": 6.836719879834334
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 76,
      "strand": "-",
      "sequence": "AATGGGCGGGGCGC",
      "score": 13.070203850439766,
      "threshold": 6.836719879834334
    }
  ]
}
```

### Example 2: Bucher native cut-offs

**User Prompt:**
> Scan this promoter with Bucher's own weight matrices and cut-offs.

**Tool Call:**
```json
{
  "tool": "find_promoter_elements_by_matrix",
  "arguments": {
    "sequence": "GGGGCTATAAAAGGGGGTGGGGGCGCGTTCGTCCTCACTCTCTTCCGCATCGCTGTCTGCGAGGGCCAGCCAATCAGCGCCCCGCCCATTGGCTGGGCGGAGCC",
    "cutoff": "native"
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "name": "TATA Box",
      "matrixId": "POL012.1",
      "position": 4,
      "strand": "+",
      "sequence": "CTATAAAAGGGGGTG",
      "score": -0.91,
      "threshold": -8.16
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 34,
      "strand": "+",
      "sequence": "TCACTCTC",
      "score": -0.59,
      "threshold": -3.75
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 46,
      "strand": "+",
      "sequence": "GCATCGCT",
      "score": -2.64,
      "threshold": -3.75
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 65,
      "strand": "+",
      "sequence": "CCAGCCAA",
      "score": -3.34,
      "threshold": -3.75
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 73,
      "strand": "+",
      "sequence": "TCAGCGCC",
      "score": -1.78,
      "threshold": -3.75
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 85,
      "strand": "+",
      "sequence": "CCATTGGC",
      "score": -2.87,
      "threshold": -3.75
    },
    {
      "name": "CCAAT Box",
      "matrixId": "POL004.1",
      "position": 64,
      "strand": "+",
      "sequence": "GCCAGCCAATCA",
      "score": -2.03,
      "threshold": -4.54
    },
    {
      "name": "CCAAT Box",
      "matrixId": "POL004.1",
      "position": 85,
      "strand": "-",
      "sequence": "CCCAGCCAATGG",
      "score": -1.86,
      "threshold": -4.54
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 11,
      "strand": "+",
      "sequence": "AGGGGGTGGGGGCG",
      "score": -3.88,
      "threshold": -4.9
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 76,
      "strand": "-",
      "sequence": "AATGGGCGGGGCGC",
      "score": -2.69,
      "threshold": -4.9
    }
  ]
}
```

### Example 3: Native cut-offs within EPD preferred regions

**User Prompt:**
> The TSS is at index 36; which elements sit where Bucher expects them?

**Tool Call:**
```json
{
  "tool": "find_promoter_elements_by_matrix",
  "arguments": {
    "sequence": "GGGGCTATAAAAGGGGGTGGGGGCGCGTTCGTCCTCACTCTCTTCCGCATCGCTGTCTGCGAGGGCCAGCCAATCAGCGCCCCGCCCATTGGCTGGGCGGAGCC",
    "cutoff": "native",
    "transcriptionStartSite": 36
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "name": "TATA Box",
      "matrixId": "POL012.1",
      "position": 4,
      "strand": "+",
      "sequence": "CTATAAAAGGGGGTG",
      "score": -0.91,
      "threshold": -8.16
    },
    {
      "name": "Cap Signal",
      "matrixId": "POL002.1",
      "position": 34,
      "strand": "+",
      "sequence": "TCACTCTC",
      "score": -0.59,
      "threshold": -3.75
    },
    {
      "name": "GC Box",
      "matrixId": "POL003.1",
      "position": 11,
      "strand": "+",
      "sequence": "AGGGGGTGGGGGCG",
      "score": -3.88,
      "threshold": -4.9
    }
  ]
}
```

## Worked Example

Example 1: identical hits (positions, strands, scores to 1e-5) to Biopython `pssm.search` at `threshold_fpr(1e-3)` with the same JASPAR matrices.

Example 2: identical to EPD SSA FindM (epd.expasy.org/ssa/findm.php, "all matches", Real PWM ×100, absolute cut-off, both strands for CCAAT/GC; run 2026-12-22) with the EPD-page matrices — FindM reports the 1-based coordinate of position 0: TATA 8 (−0.91), Initiator 37/49/68/76/88, CCAAT 72+/90−, GC 18+/84−. Example 3: TATA position 0 at −29, cap position 0 at +1, GC position 0 at −19 are inside their preferred regions; the other hits are not.

## See Also

- [find_regulatory_elements_both_strands](find_regulatory_elements_both_strands.md) — Consensus-pattern regulatory scan on both strands
- [pwm_score_thresholds](pwm_score_thresholds.md) — FPR thresholds for any PWM

## References

- Algorithm source: [Seqeron.Genomics.Analysis/MotifFinder.PromoterMatrices.cs#L89](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/MotifFinder.PromoterMatrices.cs#L89)
- Binding: [AnalysisTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Analysis/Tools/AnalysisTools.cs)
