# calibrate_invar_detection_threshold

INVAR score cut-off from patient and control cohorts, with its specificity.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `calibrate_invar_detection_threshold` |
| **Title** | Oncology — Calibrate INVAR Detection Threshold |
| **Method ID** | `OncologyAnalyzer.CalibrateInvarDetectionThreshold` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CalibrateInvarDetectionThreshold` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Turns a cohort of scored samples into the `detectionThreshold` the INVAR tools take. The cut-off is the MaxSpSe point of the patient-versus-control score distributions, and `specificity` is the share of control samples that stay below it.

Samples with fewer than `minimumInformativeReads` informative reads (default 20,000) do not enter the calibration, so an underpowered control cannot set the cut-off. When every usable control sits at zero the INVAR2 floor cut-off 1e-31 is returned at specificity 1.

At least one patient score is required; the control cohort may be empty.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CalibrateInvarDetectionThreshold`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CalibrateInvarDetectionThreshold`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S026 / D026 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `patientScores` | array | Yes | INVAR scores of the patient samples; at least one is required. |
| `controlScores` | array | Yes | INVAR scores of the control samples. |
| `minimumInformativeReads` | integer | No | Informative reads a sample needs to enter the calibration (>= 0); library default 20000. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scoreThreshold` | number | The calibrated INVAR score cut-off. |
| `specificity` | number | Share of control samples below the cut-off. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No patient score was supplied, or a score list is missing. |
| 1001 | A score is not finite or is negative, the informative reads are negative, or the minimum is. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Five patients against ten controls

**User Prompt:**
> Calibrate the INVAR cut-off from these patient and control scores.

**Expected Tool Call:**

```json
{
  "tool": "calibrate_invar_detection_threshold",
  "arguments": {
    "patientScores": [
      {
        "score": 0.002,
        "mutantReadsPresent": true,
        "informativeReads": 50000
      },
      {
        "score": 0.01,
        "mutantReadsPresent": true,
        "informativeReads": 50000
      },
      {
        "score": 0.0004,
        "mutantReadsPresent": true,
        "informativeReads": 50000
      },
      {
        "score": 0.03,
        "mutantReadsPresent": true,
        "informativeReads": 50000
      },
      {
        "score": 0.0008,
        "mutantReadsPresent": true,
        "informativeReads": 50000
      }
    ],
    "controlScores": [
      {
        "score": 0,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.001,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.0002,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.003,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.0005,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.0009,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      },
      {
        "score": 0.004,
        "mutantReadsPresent": true,
        "informativeReads": 60000
      }
    ]
  }
}
```

**Response:**

```json
{
  "scoreThreshold": 0.0013999999999999985,
  "specificity": 0.8
}
```

TestSpec D026 (ONCO-MRD-001 M38): the MaxSpSe cut-off is 0.0014, below which 8 of the 10 controls fall, i.e. a specificity of 0.8.

## Performance

- **Time Complexity:** O(n log n)
- **Space Complexity:** O(n)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal](estimate_invar_signal.md)
- [score_invar_control](score_invar_control.md)
