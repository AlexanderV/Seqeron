# somatic_score

Somatic confidence of one variant: tumour allele fraction minus matched-normal allele fraction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `somatic_score` |
| **Tool Title** | Oncology — Somatic Score |
| **Method ID** | `OncologyAnalyzer.CalculateSomaticScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.SomaticScore` |
| **Backing Unit** | ONCO-SOMATIC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The tumour-minus-normal allele-fraction evidence, clamped to `[0, 1]`: a variant seen only in the tumour scores its tumour VAF, a variant equally present in the matched normal scores 0. It is the `somaticScore` field that [`call_somatic_mutations`](call_somatic_mutations.md) reports per call, exposed for a single variant.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CalculateSomaticScore`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.SomaticScore`)
- Algorithm doc: [Somatic_Mutation_Calling.md](../../../algorithms/Oncology/Somatic_Mutation_Calling.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SOMATIC-001-Evidence.md](../../../Evidence/ONCO-SOMATIC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SOMATIC-001.md](../../../../tests/TestSpecs/ONCO-SOMATIC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variant` | object | Yes | — | The variant with its tumour and matched-normal alt and total read counts. |

### `variant` / `variants[]` - observed variant with its read evidence (`VariantObservationItem`)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `chromosome` | string | Yes | Contig / chromosome identifier. |
| `position` | integer | Yes | 1-based reference position of the variant. |
| `referenceAllele` | string | Yes | Reference allele. |
| `alternateAllele` | string | Yes | Alternate (observed) allele. |
| `tumorAltReads` | integer | Yes | Reads supporting the alternate allele in the tumour (0 <= alt <= total). |
| `tumorTotalReads` | integer | Yes | Total covering reads at the site in the tumour (>= 0). |
| `normalAltReads` | integer | Yes | Reads supporting the alternate allele in the matched normal (0 <= alt <= total). |
| `normalTotalReads` | integer | Yes | Total covering reads at the site in the matched normal (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `somaticScore` | number | Somatic confidence in [0, 1]. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variant` is null (`ArgumentNullException`). |
| 1001 | A read count is negative, or `altReads > totalReads`. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Tumour 25/100 with a clean normal

**User Prompt:**
> How confident is this variant somatic: 25 of 100 tumour reads, 0 of 100 normal reads?

**Expected Tool Call:**

```json
{
  "tool": "somatic_score",
  "arguments": {
    "variant": {
      "chromosome": "chr7",
      "position": 140753336,
      "referenceAllele": "A",
      "alternateAllele": "T",
      "tumorAltReads": 25,
      "tumorTotalReads": 100,
      "normalAltReads": 0,
      "normalTotalReads": 100
    }
  }
}
```

**Response:**

```json
{
  "somaticScore": 0.25
}
```

0.25 - 0.00 = 0.25 (TestSpec MCP-ONCO-001 D178; ONCO-SOMATIC-001 M1).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Saunders, C. T. et al. (2012). Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. *Bioinformatics* 28(14):1811-1817.

## See Also

[call_somatic_mutations](call_somatic_mutations.md), [filter_germline_variants](filter_germline_variants.md), [variant_allele_fraction](variant_allele_fraction.md)
