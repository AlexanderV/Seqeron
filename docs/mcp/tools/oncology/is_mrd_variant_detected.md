# is_mrd_variant_detected

Whether one tracked marker has enough plasma mutant reads to count as detected.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_mrd_variant_detected` |
| **Title** | Oncology — Is MRD Variant Detected |
| **Method ID** | `OncologyAnalyzer.IsVariantDetected` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsMrdVariantDetected` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The per-locus half of the MRD rule: a tracked marker is detected when its plasma mutant reads reach `minSupportingReads`. The library default is 1, the tumour-informed setting where a single confirmed read at a known patient-specific locus is signal.

`detect_mrd` applies this test to a whole panel and adds the panel-level positivity threshold.

A marker may not have more mutant reads than covering reads.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IsMrdVariantDetected`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IsVariantDetected`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S141 / D141 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `marker` | object | Yes | The tracked marker with its plasma mutant and total read counts. |
| `minSupportingReads` | integer | No | Minimum plasma mutant reads for a detected locus (>= 1); library default 1. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isDetected` | boolean | Whether the marker reaches the supporting-read cut-off. |

## Errors

| Code | Message |
|------|---------|
| 1001 | There cannot be more mutant reads than covering reads. |
| 1001 | The minimum supporting reads is below 1. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A single mutant read at the default cut-off

**User Prompt:**
> Is a marker with 1 mutant read out of 200 detected?

**Expected Tool Call:**

```json
{
  "tool": "is_mrd_variant_detected",
  "arguments": {
    "marker": {
      "chromosome": "chr1",
      "position": 100,
      "referenceAllele": "A",
      "alternateAllele": "T",
      "plasmaAltReads": 1,
      "plasmaTotalReads": 200
    }
  }
}
```

**Response:**

```json
{
  "isDetected": true
}
```

TestSpec D141 (ONCO-MRD-001 M1): one read reaches the default cut-off of 1.

### Example 2: Two reads against a cut-off of three

**Expected Tool Call:**

```json
{
  "tool": "is_mrd_variant_detected",
  "arguments": {
    "marker": {
      "chromosome": "chr1",
      "position": 100,
      "referenceAllele": "A",
      "alternateAllele": "T",
      "plasmaAltReads": 2,
      "plasmaTotalReads": 200
    },
    "minSupportingReads": 3
  }
}
```

**Response:**

```json
{
  "isDetected": false
}
```

TestSpec D141 (ONCO-MRD-001 M3): a stricter cut-off rejects the locus; three reads would pass it.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- Reinert, T. et al. (2019). Analysis of plasma cell-free DNA by ultradeep sequencing in patients with stages I to III colorectal cancer. *JAMA Oncology* 5(8):1124-1131.

## See Also

- [detect_mrd](detect_mrd.md)
- [track_variants_over_time](track_variants_over_time.md)
