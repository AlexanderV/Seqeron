# call_variant_origin

Call each biopsy variant as tumour-derived, clonal haematopoiesis or germline.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `call_variant_origin` |
| **Title** | Oncology — Call Variant Origin from Matched WBC |
| **Method ID** | `OncologyAnalyzer.CallVariantOrigin` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CallVariantOrigin` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Compares each biopsy variant with the matched white-blood-cell observation at the same locus. A variant whose WBC allele fraction reaches `wbcVafFold` times the tumour's, with at least `chipMinWbcVaf` allele fraction and `minWbcAltReads` supporting reads, is called clonal haematopoiesis; a locus with no WBC observation at all is tumour-derived.

`wbcVafFold` defaults to 2.0; the Bolton protocol uses 1.5 for a lymph-node biopsy site, where the infiltrating blood cells raise the apparent WBC fraction.

Each call reports the WBC evidence it used, so a borderline call can be inspected.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CallVariantOrigin`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CallVariantOrigin`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S032 / D032 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | The tumour-biopsy variants; their vaf is the tumour allele fraction. |
| `whiteBloodCellObservations` | array | Yes | The matched white-blood-cell observations, one per locus; a locus that is absent is tumour-derived. |
| `wbcVafFold` | number | No | Minimum white-blood-cell to tumour allele-fraction ratio (>= 1); library default 2.0, use 1.5 for a lymph-node biopsy site. |
| `chipMinWbcVaf` | number | No | Minimum white-blood-cell allele fraction for a CH call, in (0, 1]; library default 0.02. |
| `minWbcAltReads` | integer | No | Minimum white-blood-cell mutant reads for a CH call (>= 1); library default 10. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | array | One call per input variant, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fraction in [0, 1] is required, or a read count is negative. |
| 1001 | The allele-fraction fold is below 1, the minimum WBC allele fraction is outside (0, 1], or the minimum WBC reads is below 1. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A DNMT3A variant three times higher in white blood cells

**User Prompt:**
> Is this DNMT3A biopsy variant tumour-derived or clonal haematopoiesis?

**Expected Tool Call:**

```json
{
  "tool": "call_variant_origin",
  "arguments": {
    "variants": [
      {
        "chromosome": "1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "vaf": 0.1
      }
    ],
    "whiteBloodCellObservations": [
      {
        "chromosome": "1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "vaf": 0.3,
        "altReads": 40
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
        "chromosome": "1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "vaf": 0.1,
        "altReads": 0
      },
      "origin": "Chip",
      "wbcVaf": 0.3,
      "wbcAltReads": 40
    }
  ]
}
```

TestSpec D032 (ONCO-CHIP-001 M9): the WBC allele fraction is three times the tumour's, above the default fold of 2, with 40 supporting reads.

### Example 2: No matched WBC observation

**Expected Tool Call:**

```json
{
  "tool": "call_variant_origin",
  "arguments": {
    "variants": [
      {
        "chromosome": "1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "vaf": 0.1
      }
    ],
    "whiteBloodCellObservations": []
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "variant": {
        "chromosome": "1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "vaf": 0.1,
        "altReads": 0
      },
      "origin": "Tumor",
      "wbcVaf": 0.0,
      "wbcAltReads": 0
    }
  ]
}
```

TestSpec D032 (ONCO-CHIP-001 M10): a locus the white blood cells do not report is tumour-derived.

## Performance

- **Time Complexity:** O(variants + observations)
- **Space Complexity:** O(variants)

## References

- Bolton, K. L. et al. (2020). Cancer therapy shapes the fitness landscape of clonal hematopoiesis. *Nature Genetics* 52(11):1219-1226.
- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.

## See Also

- [filter_chip](filter_chip.md)
- [call_cfdna_variant_origin](call_cfdna_variant_origin.md)
