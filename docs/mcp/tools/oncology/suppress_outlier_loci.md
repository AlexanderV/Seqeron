# suppress_outlier_loci

Flag tracked loci whose signal is too high to come from the sample's own tumour fraction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `suppress_outlier_loci` |
| **Title** | Oncology — Suppress INVAR Outlier Loci |
| **Method ID** | `OncologyAnalyzer.SuppressOutlierLoci` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.SuppressOutlierLoci` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Guards the INVAR signal against single noisy loci. The null tumour fraction is pooled over the loci - loci above `alleleFrequencyThreshold` or `maximumMutantReads` are left out of that estimate so a true outlier cannot inflate its own null - and every locus is then tested with a binomial tail probability against it. The significance level is Bonferroni-corrected by the number of loci behind the estimate.

Each locus comes back with its own tail probability and the verdict, so the caller can see why a locus was dropped. The loci themselves are returned unchanged.

At least one locus is required.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.SuppressOutlierLoci`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.SuppressOutlierLoci`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S182 / D182 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | array | Yes | Tracked patient-specific loci; at least one is required. |
| `outlierSuppression` | number | No | Significance level of the binomial outlier test, in (0, 1); library default 0.05. |
| `alleleFrequencyThreshold` | number | No | Allele-frequency ceiling above which a locus is not pooled into the null estimate, in (0, 1]; library default 0.01. |
| `maximumMutantReads` | integer | No | Mutant-read ceiling above which a locus is not pooled into the null estimate (>= 0); library default 10. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `loci` | array | One verdict per input locus, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No locus was supplied, or there are more mutant reads than covering reads. |
| 1001 | The significance level is outside (0, 1), the allele-frequency threshold outside (0, 1], or the mutant-read ceiling negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Nine quiet loci and one hot locus

**User Prompt:**
> Which of these ten tracked loci is an outlier?

**Expected Tool Call:**

```json
{
  "tool": "suppress_outlier_loci",
  "arguments": {
    "loci": [
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001
      },
      {
        "plasmaAltReads": 50,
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
  "loci": [
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 1,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": false,
      "binomialTailProbability": 0.6323045752290356
    },
    {
      "locus": {
        "plasmaAltReads": 50,
        "plasmaTotalReads": 1000,
        "tumorAlleleFraction": 0.4,
        "backgroundErrorRate": 0.001,
        "backgroundDepth": 0,
        "locusNoisePass": true,
        "bothStrandsPass": true,
        "outlierPass": true
      },
      "isOutlier": true,
      "binomialTailProbability": 3.7264670792676273e-66
    }
  ]
}
```

TestSpec D182 (ONCO-MRD-001 M22): the nine loci at 1/1000 are consistent with the pooled null, while 50/1000 has a tail probability of 4e-66 and is suppressed.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.
- INVAR2 pipeline, `R/shared/detectionFunctions.R` and `outlierSuppression.R` (Wan et al. 2020).

## See Also

- [estimate_invar_signal](estimate_invar_signal.md)
- [estimate_locus_background](estimate_locus_background.md)
- [is_invar_contamination_risk](is_invar_contamination_risk.md)
