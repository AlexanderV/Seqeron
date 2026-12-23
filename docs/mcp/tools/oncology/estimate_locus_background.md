# estimate_locus_background

Background error rate of one locus from a control cohort, with the noise verdict.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_locus_background` |
| **Title** | Oncology — Estimate INVAR Locus Background |
| **Method ID** | `OncologyAnalyzer.EstimateLocusBackground` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateLocusBackground` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Estimates how often the alternate allele is seen at this locus in samples that cannot contain the patient's tumour, which is the `backgroundErrorRate` the detection model subtracts. The rate is the pooled mutant reads over the pooled depth of the control cohort.

The locus-noise verdict is the INVAR `LOCUS_NOISE.PASS` flag: a locus fails when more than `controlProportion` of the control samples carry any signal, or when the pooled rate exceeds `maxBackgroundAlleleFrequency`. A failing locus is excluded from the patient's signal.

At least one control observation is required and each must name its sample.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.EstimateLocusBackground`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.EstimateLocusBackground`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S085 / D085 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `controlObservations` | array | Yes | One observation per control sample at this locus; at least one is required and each must name its sample. |
| `controlProportion` | number | No | Share of control samples that may carry signal before the locus is called noisy, in (0, 1]; library default 0.1. |
| `maxBackgroundAlleleFrequency` | number | No | Pooled background allele frequency that still passes, in (0, 1]; library default 0.01. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `backgroundErrorRate` | number | Pooled mutant reads over pooled depth of the control cohort. |
| `controlSampleCount` | integer | Control samples behind the estimate. |
| `controlSamplesWithSignal` | integer | Control samples that carry at least one mutant read. |
| `locusNoisePass` | boolean | INVAR LOCUS_NOISE.PASS verdict of the locus. |
| `backgroundDepth` | integer | Pooled depth the rate was estimated from (INVAR BACKGROUND_DP). |

## Errors

| Code | Message |
|------|---------|
| 1001 | No control observation was supplied, or one does not name its sample. |
| 1001 | A mutant-read count exceeds the covering reads, or a count is negative. |
| 1001 | The control proportion or the background ceiling is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One of twenty controls carries a single read

**User Prompt:**
> What background error rate does this locus have over 20 controls at 1000x?

**Expected Tool Call:**

```json
{
  "tool": "estimate_locus_background",
  "arguments": {
    "controlObservations": [
      {
        "controlSampleId": "C0",
        "altForwardReads": 0,
        "altReverseReads": 1,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C1",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C2",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C3",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C4",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C5",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C6",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C7",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C8",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C9",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C10",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C11",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C12",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C13",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C14",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C15",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C16",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C17",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C18",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      },
      {
        "controlSampleId": "C19",
        "altForwardReads": 0,
        "altReverseReads": 0,
        "totalReads": 1000
      }
    ]
  }
}
```

**Response:**

```json
{
  "backgroundErrorRate": 5e-05,
  "controlSampleCount": 20,
  "controlSamplesWithSignal": 1,
  "locusNoisePass": true,
  "backgroundDepth": 20000
}
```

TestSpec D085 (ONCO-MRD-001 M24): 1 mutant read in 20,000 pooled reads is 5e-5, and one of twenty controls (5 %) is within the 10 % control proportion, so the locus passes.

## Performance

- **Time Complexity:** O(controls)
- **Space Complexity:** O(1)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [passes_both_strands_filter](passes_both_strands_filter.md)
- [estimate_context_backgrounds](estimate_context_backgrounds.md)
- [suppress_outlier_loci](suppress_outlier_loci.md)
