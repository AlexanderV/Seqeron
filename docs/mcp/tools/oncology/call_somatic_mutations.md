# call_somatic_mutations

Classify tumour / matched-normal variants as Somatic, Germline or NotDetected from their allele fractions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `call_somatic_mutations` |
| **Tool Title** | Oncology — Call Somatic Mutations |
| **Method ID** | `OncologyAnalyzer.CallSomaticMutations` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CallSomaticMutations` |
| **Backing Unit** | ONCO-SOMATIC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Applies the tumour / matched-normal allele-fraction rule of Strelka to every supplied variant, in input order: a variant whose tumour VAF does not reach `tumorVafThreshold` is `NotDetected`; a detected variant whose matched-normal VAF exceeds `normalVafThreshold` is `Germline`; otherwise it is `Somatic`. Each call carries the two empirical allele fractions and the somatic confidence of [`somatic_score`](somatic_score.md).

The thresholds default to the library constants `DefaultTumorVafThreshold = 0.05` and `DefaultNormalVafThreshold = 0.01`. For the likelihood-based Mutect2 model use [`call_somatic_mutations_mutect2`](call_somatic_mutations_mutect2.md); to keep only the somatic calls use [`filter_germline_variants`](filter_germline_variants.md).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CallSomaticMutations`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.CallSomaticMutations`)
- Algorithm doc: [Somatic_Mutation_Calling.md](../../../algorithms/Oncology/Somatic_Mutation_Calling.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SOMATIC-001-Evidence.md](../../../Evidence/ONCO-SOMATIC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SOMATIC-001.md](../../../../tests/TestSpecs/ONCO-SOMATIC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variants` | object[] | Yes | — | Variants with tumour and matched-normal alt and total read counts. |
| `tumorVafThreshold` | number | No | 0.05 | Minimum tumour VAF for detection, in [0, 1]; library default 0.05. |
| `normalVafThreshold` | number | No | 0.01 | Maximum matched-normal VAF a somatic call may show, in [0, 1]; library default 0.01. |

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
| `calls` | object[] | One call per input variant, in input order: `variant`, `tumorVaf`, `normalVaf`, `status` (`Somatic` \| `Germline` \| `NotDetected`) and `somaticScore`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variants` or an element is null (`ArgumentNullException`). |
| 1001 | A read count is negative, or `altReads > totalReads`. |
| 1001 | A threshold is outside [0, 1] or not finite. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: One somatic and one germline variant

**User Prompt:**
> Classify these two tumour/normal variants.

**Expected Tool Call:**

```json
{
  "tool": "call_somatic_mutations",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr7",
        "position": 140753336,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 25,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr17",
        "position": 7676154,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "tumorAltReads": 48,
        "tumorTotalReads": 100,
        "normalAltReads": 50,
        "normalTotalReads": 100
      }
    ]
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "variant": {
        "chromosome": "chr7",
        "position": 140753336,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 25,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      "tumorVaf": 0.25,
      "normalVaf": 0.0,
      "status": "Somatic",
      "somaticScore": 0.25
    },
    {
      "variant": {
        "chromosome": "chr17",
        "position": 7676154,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "tumorAltReads": 48,
        "tumorTotalReads": 100,
        "normalAltReads": 50,
        "normalTotalReads": 100
      },
      "tumorVaf": 0.48,
      "normalVaf": 0.5,
      "status": "Germline",
      "somaticScore": 0.0
    }
  ]
}
```

Tumour 25/100 with a clean normal clears 0.05 and stays under 0.01 in the normal -> `Somatic`, confidence 0.25 - 0.00 = 0.25; tumour 48/100 with normal 50/100 is detected but the normal VAF of 0.5 exceeds 0.01 -> `Germline` (TestSpec MCP-ONCO-001 D030; ONCO-SOMATIC-001 M1/M2).

## Performance

- **Time Complexity:** O(n) over the variants
- **Space Complexity:** O(n)

## References

- Saunders, C. T. et al. (2012). Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. *Bioinformatics* 28(14):1811-1817.
- GATK `VariantAnnotator` / Mutect2 `FORMAT/AF` definition (alt-supporting reads over covering reads).

## See Also

[filter_germline_variants](filter_germline_variants.md), [somatic_score](somatic_score.md), [call_somatic_mutations_mutect2](call_somatic_mutations_mutect2.md), [variant_allele_fraction](variant_allele_fraction.md)
