# estimate_invar_signal

INVAR2 maximum-likelihood ctDNA fraction and generalised likelihood-ratio statistic.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_invar_signal` |
| **Title** | Oncology — Estimate INVAR Signal |
| **Method ID** | `OncologyAnalyzer.EstimateInvarSignal` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateInvarSignal` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Fits the INVAR2 detection model over the tracked patient-specific loci: the ctDNA fraction is estimated by expectation maximisation (`estimate_p_EM`) and tested against the background-only null with a generalised likelihood ratio (`calc_likelihood_ratio`). The sample is called detected when that statistic reaches `detectionThreshold`, which is 0 by default, i.e. every sample with any positive signal.

In practice the threshold comes from [calibrate_invar_detection_threshold](calibrate_invar_detection_threshold.md), run over a control cohort, rather than being left at 0.

`integratedMutantAlleleFractionV2` is always present and is an explicit `null` when the IMAFv2 is undefined for the input (Evidence INV-7).

At least one locus must carry a tumour allele fraction above 0, otherwise there is no signal to estimate.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.EstimateInvarSignal`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.EstimateInvarSignal`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S083 / D083 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | array | Yes | Tracked patient-specific loci; at least one must carry a tumour allele fraction above 0. |
| `detectionThreshold` | number | No | Minimum likelihood-ratio statistic for a detection (>= 0); library default 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `integratedMutantAlleleFractionV2` | number \| null | The IMAFv2 of the same loci, or null when it is undefined. |
| `estimatedTumorFraction` | number | Maximum-likelihood ctDNA fraction p-hat. |
| `likelihoodRatio` | number | Generalised likelihood-ratio statistic against the background-only model. |
| `detected` | boolean | Whether the statistic reaches the detection threshold. |
| `locusCount` | integer | Loci the estimate was computed from. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No locus carries a tumour allele fraction above 0. |
| 1001 | There cannot be more mutant reads than covering reads, or a background error rate is outside [0, 1). |
| 1001 | The detection threshold is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Fifty loci at 0.5 % plasma signal

**User Prompt:**
> Run the INVAR detection model over 50 tracked loci with 5 mutant reads in 1000.

**Expected Tool Call:**

```json
{
  "tool": "estimate_invar_signal",
  "arguments": {
    "loci": [
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 5,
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
  "integratedMutantAlleleFractionV2": 0.01,
  "estimatedTumorFraction": 0.010020040080160301,
  "likelihoodRatio": 0.004055208279659564,
  "detected": true,
  "locusCount": 50
}
```

TestSpec D083 (ONCO-MRD-001 M15): the 50 identical loci give p-hat = 0.01002 and a likelihood ratio of 0.00406, which clears the default threshold of 0.

## Performance

- **Time Complexity:** O(loci x EM iterations)
- **Space Complexity:** O(loci)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal_with_size](estimate_invar_signal_with_size.md)
- [calibrate_invar_detection_threshold](calibrate_invar_detection_threshold.md)
- [integrated_mutant_allele_fraction](integrated_mutant_allele_fraction.md)
