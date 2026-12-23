# vaf_confidence_interval

Wilson score confidence interval of a variant allele fraction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `vaf_confidence_interval` |
| **Tool Title** | Oncology — VAF Confidence Interval |
| **Method ID** | `OncologyAnalyzer.CalculateVAFConfidenceInterval` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.VafConfidenceInterval` |
| **Backing Unit** | ONCO-VAF-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Returns the point estimate `vaf = altReads / totalReads` together with the Wilson score interval of that binomial proportion at the requested two-sided `confidence` level. The Wilson interval stays inside `[0, 1]` and does not degenerate at 0 or 1, which is why it is preferred to the Wald interval for the low allele fractions typical of somatic and ctDNA work.

Coverage is required: at `totalReads = 0` the interval is undefined and the call is rejected. `confidence` must be strictly inside `(0, 1)`; the library default is 0.95.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CalculateVAFConfidenceInterval`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.VafConfidenceInterval`)
- Algorithm doc: [Variant_Allele_Frequency.md](../../../algorithms/Oncology/Variant_Allele_Frequency.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-VAF-001-Evidence.md](../../../Evidence/ONCO-VAF-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-VAF-001.md](../../../../tests/TestSpecs/ONCO-VAF-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `altReads` | integer | Yes | — | Alternate-supporting reads (0 <= altReads <= totalReads). |
| `totalReads` | integer | Yes | — | Total covering reads at the site (> 0); the interval is undefined at zero coverage. |
| `confidence` | number | No | 0.95 | Two-sided confidence level in (0, 1), exclusive; library default 0.95. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `vaf` | number | Point estimate `altReads / totalReads`. |
| `lower` | number | Lower bound of the Wilson score interval. |
| `upper` | number | Upper bound of the Wilson score interval. |
| `confidence` | number | Two-sided confidence level the interval was computed at. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A read count is negative, `altReads > totalReads`, or `totalReads = 0` (the interval is undefined without coverage). |
| 1001 | `confidence` is outside the open interval (0, 1), or not finite. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: 25 of 100 reads at 95 %

**User Prompt:**
> Give the 95 % confidence interval of a VAF of 25/100.

**Expected Tool Call:**

```json
{
  "tool": "vaf_confidence_interval",
  "arguments": {
    "altReads": 25,
    "totalReads": 100
  }
}
```

**Response:**

```json
{
  "vaf": 0.25,
  "lower": 0.17545211362287677,
  "upper": 0.343044635480616,
  "confidence": 0.95
}
```

The published Wilson score interval of 25 successes in 100 trials, (0.1755, 0.3430) at z = 1.9599639845 (Wilson 1927; TestSpec MCP-ONCO-001 D186 - "0.25 centre with the Wilson bounds"). The bounds are shown to full double precision; the centre of the Wilson interval itself, 0.2592, is not the reported `vaf`, which is the plain point estimate.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Wilson, E. B. (1927). Probable Inference, the Law of Succession, and Statistical Inference. *Journal of the American Statistical Association* 22(158):209-212.
- GATK `VariantAnnotator` / Mutect2 `FORMAT/AF` definition (alt-supporting reads over covering reads).

## See Also

[variant_allele_fraction](variant_allele_fraction.md), [adjust_vaf_for_purity](adjust_vaf_for_purity.md)
