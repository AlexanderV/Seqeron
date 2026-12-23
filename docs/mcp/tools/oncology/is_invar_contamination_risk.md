# is_invar_contamination_risk

Whether a sample's pooled patient-specific signal is high enough to suggest contamination.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_invar_contamination_risk` |
| **Title** | Oncology — INVAR Contamination Risk |
| **Method ID** | `OncologyAnalyzer.IsInvarContaminationRisk` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsInvarContaminationRisk` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Pools the patient-specific loci of a sample and compares their aggregate allele frequency with `alleleFrequencyThreshold`. A sample above it is flagged: in a control or a pre-treatment sample that much signal usually means cross-sample contamination rather than ctDNA.

Loci whose `locusNoisePass` is false are excluded from the pool, so a single blacklisted noisy locus cannot raise the flag.

An empty locus list is not a risk and returns false.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IsInvarContaminationRisk`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IsInvarContaminationRisk`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S140 / D140 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `patientSpecificLoci` | array | Yes | The patient-specific loci observed in the sample; loci that fail the locus-noise filter are excluded. |
| `alleleFrequencyThreshold` | number | No | Pooled allele frequency above which the sample is flagged, in [0, 1]; library default 0.01. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isContaminationRisk` | boolean | Whether the sample is flagged as a contamination risk. |

## Errors

| Code | Message |
|------|---------|
| 1001 | There cannot be more mutant reads than covering reads. |
| 1001 | The threshold is outside [0, 1], or a background error rate is outside [0, 1). |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Pooled frequency just above the threshold

**User Prompt:**
> Is this sample a contamination risk? One locus with 21/1000 reads and one clean locus.

**Expected Tool Call:**

```json
{
  "tool": "is_invar_contamination_risk",
  "arguments": {
    "patientSpecificLoci": [
      {
        "plasmaAltReads": 21,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 0,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      }
    ]
  }
}
```

**Response:**

```json
{
  "isContaminationRisk": true
}
```

TestSpec D140 (ONCO-MRD-001 M28): 21 of 2000 pooled reads is above the 1 % threshold; at 20 reads the same sample is not flagged.

### Example 2: No locus at all

**Expected Tool Call:**

```json
{
  "tool": "is_invar_contamination_risk",
  "arguments": {
    "patientSpecificLoci": []
  }
}
```

**Response:**

```json
{
  "isContaminationRisk": false
}
```

TestSpec D140 (ONCO-MRD-001 B1).

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_locus_background](estimate_locus_background.md)
- [suppress_outlier_loci](suppress_outlier_loci.md)
