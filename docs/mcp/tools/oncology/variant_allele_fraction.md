# variant_allele_fraction

Variant allele fraction: alternate-supporting reads divided by the covering reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `variant_allele_fraction` |
| **Tool Title** | Oncology — Variant Allele Fraction |
| **Method ID** | `OncologyAnalyzer.CalculateVAF` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.VariantAlleleFraction` |
| **Backing Unit** | ONCO-VAF-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`vaf = altReads / totalReads`, the `FORMAT/AF` quantity of GATK. The fraction is in `[0, 1]`: `altReads` may not exceed `totalReads`, and neither may be negative.

At zero coverage the quotient `0/0` is undefined; ONCO-VAF-001 fixes the reported value as 0 ("totalReads = 0 implies VAF undefined (0/0); treated as 0 (no coverage)"), so the tool returns 0 rather than an error. A non-finite value would be reported as JSON `null` (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CalculateVAF`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.VariantAlleleFraction`)
- Algorithm doc: [Variant_Allele_Frequency.md](../../../algorithms/Oncology/Variant_Allele_Frequency.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-VAF-001-Evidence.md](../../../Evidence/ONCO-VAF-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-VAF-001.md](../../../../tests/TestSpecs/ONCO-VAF-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `altReads` | integer | Yes | — | Alternate-supporting reads (0 <= altReads <= totalReads). |
| `totalReads` | integer | Yes | — | Total covering reads at the site (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variantAlleleFraction` | number \| null | Allele fraction alt / total in [0, 1]; 0 at zero coverage; null when not finite. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A read count is negative, or `altReads > totalReads` (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: 25 of 100 reads

**User Prompt:**
> What is the VAF for 25 alternate reads out of 100?

**Expected Tool Call:**

```json
{
  "tool": "variant_allele_fraction",
  "arguments": {
    "altReads": 25,
    "totalReads": 100
  }
}
```

**Response:**

```json
{
  "variantAlleleFraction": 0.25
}
```

25 / 100 (TestSpec MCP-ONCO-001 D187; ONCO-VAF-001 M1-M4).

### Example 2: Homozygous alternate and absent allele

**User Prompt:**
> And for 10 of 10, and 0 of 10?

**Expected Tool Call:**

```json
{
  "tool": "variant_allele_fraction",
  "arguments": {
    "altReads": 0,
    "totalReads": 10
  }
}
```

**Response:**

```json
{
  "variantAlleleFraction": 0.0
}
```

0 / 10 = 0; the companion row 10 / 10 = 1.0 is the other bound of the same Evidence set (ONCO-VAF-001 M1-M4).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- GATK `VariantAnnotator` / Mutect2 `FORMAT/AF` definition (alt-supporting reads over covering reads).
- Saunders, C. T. et al. (2012). Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. *Bioinformatics* 28(14):1811-1817.

## See Also

[vaf_confidence_interval](vaf_confidence_interval.md), [adjust_vaf_for_purity](adjust_vaf_for_purity.md), [somatic_score](somatic_score.md)
