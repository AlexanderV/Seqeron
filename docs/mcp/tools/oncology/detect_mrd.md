# detect_mrd

MRD status of one plasma sample against a tumour-informed marker panel.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_mrd` |
| **Title** | Oncology — Detect MRD |
| **Method ID** | `OncologyAnalyzer.DetectMRD` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectMrd` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the Signatera-style two-of-panel rule: each marker is tested for supporting reads and the sample is called `Positive` when at least `positivityThreshold` of them are detected. The default threshold is 2 of up to 16 tracked markers, which is what keeps a single stochastic read from calling a patient positive.

The result also carries the depth-weighted integrated mutant allele fraction over the panel (pooled mutant reads / pooled covering reads) and, when `genomeEquivalents` is supplied, the Poisson detection probability of the sample at that fraction. With the default of 0 genome equivalents that probability is 0.

An empty panel is rejected: MRD cannot be assessed without a marker.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.DetectMrd`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.DetectMRD`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S074 / D074 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tumorMarkers` | array | Yes | Tracked markers with their plasma mutant and total read counts. |
| `positivityThreshold` | integer | No | Detected markers needed for a Positive call (>= 1); library default 2. |
| `minSupportingReads` | integer | No | Minimum plasma mutant reads for a detected locus (>= 1); library default 1. |
| `genomeEquivalents` | integer | No | Sequenced haploid genome equivalents of the sample (>= 0), used for the Poisson detection probability; library default 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `status` | string | MRD status name: Positive or Negative. |
| `detectedVariantCount` | integer | Markers that reached the supporting-read cut-off. |
| `trackedVariantCount` | integer | Markers supplied. |
| `integratedMutantAlleleFraction` | number | Depth-weighted mutant fraction over the panel (pooled mutant reads / pooled covering reads). |
| `detectionProbability` | number | Poisson detection probability at the supplied genome equivalents; 0 when none was supplied. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Cannot assess MRD against an empty marker panel. |
| 1001 | There cannot be more mutant reads than covering reads. |
| 1001 | The positivity threshold or the minimum supporting reads is below 1, or the genome equivalents are negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two of three markers detected

**User Prompt:**
> Is this plasma sample MRD-positive? Markers with 5, 4 and 0 mutant reads at 10,000x.

**Expected Tool Call:**

```json
{
  "tool": "detect_mrd",
  "arguments": {
    "tumorMarkers": [
      {
        "chromosome": "chr1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "plasmaAltReads": 5,
        "plasmaTotalReads": 10000
      },
      {
        "chromosome": "chr2",
        "position": 200,
        "referenceAllele": "C",
        "alternateAllele": "G",
        "plasmaAltReads": 4,
        "plasmaTotalReads": 10000
      },
      {
        "chromosome": "chr3",
        "position": 300,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "plasmaAltReads": 0,
        "plasmaTotalReads": 10000
      }
    ]
  }
}
```

**Response:**

```json
{
  "status": "Positive",
  "detectedVariantCount": 2,
  "trackedVariantCount": 3,
  "integratedMutantAlleleFraction": 0.0003,
  "detectionProbability": 0.0
}
```

TestSpec D074 (ONCO-MRD-001 M5): two markers carry reads, which reaches the default threshold of 2. The integrated fraction is the pooled 9 / 30000; the detection probability is 0 because no genome-equivalent count was supplied.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Reinert, T. et al. (2019). Analysis of plasma cell-free DNA by ultradeep sequencing in patients with stages I to III colorectal cancer. *JAMA Oncology* 5(8):1124-1131.
- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.

## See Also

- [is_mrd_variant_detected](is_mrd_variant_detected.md)
- [track_variants_over_time](track_variants_over_time.md)
- [integrated_mutant_allele_fraction](integrated_mutant_allele_fraction.md)
