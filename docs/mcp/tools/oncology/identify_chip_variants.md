# identify_chip_variants

Select the variants that look like clonal haematopoiesis (gene panel and VAF).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_chip_variants` |
| **Title** | Oncology — Identify CHIP Variants |
| **Method ID** | `OncologyAnalyzer.IdentifyCHIPVariants` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyChipVariants` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Screens a call set for clonal-haematopoiesis candidates on two criteria: the variant falls in a CHIP gene, and its allele fraction reaches `minVaf`, the 2 % of the CHIP definition.

`isMale` applies the doubled threshold to X-linked genes: with a single active X chromosome a clone of the same size shows twice the allele fraction, so 4 % is the equivalent cut-off.

The variants come back unchanged, in input order. A caller-supplied `chipGenes` panel replaces the bundled one.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IdentifyChipVariants`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IdentifyCHIPVariants`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S126 / D126 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | The variants to screen, each with its gene symbol and allele fraction. |
| `chipGenes` | array | No | Optional gene panel that REPLACES the bundled one; omit for the bundled panel. An empty panel is rejected. |
| `minVaf` | number | No | Minimum allele fraction of a CHIP variant, in (0, 1]; library default 0.02. |
| `isMale` | boolean | No | true applies the doubled threshold to X-linked genes (one active X chromosome); library default false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | The variants that meet both criteria, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fraction in [0, 1] is required. |
| 1001 | The minimum allele fraction is outside (0, 1], or a replacement gene panel names no gene. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two of four variants look like CHIP

**User Prompt:**
> Which of these four variants are clonal haematopoiesis candidates?

**Expected Tool Call:**

```json
{
  "tool": "identify_chip_variants",
  "arguments": {
    "variants": [
      {
        "chromosome": "2",
        "position": 25234374,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "vaf": 0.05
      },
      {
        "chromosome": "2",
        "position": 25240000,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "gene": "DNMT3A",
        "vaf": 0.01
      },
      {
        "chromosome": "7",
        "position": 55191822,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "EGFR",
        "vaf": 0.3
      },
      {
        "chromosome": "4",
        "position": 105235000,
        "referenceAllele": "A",
        "alternateAllele": "G",
        "gene": "TET2",
        "vaf": 0.02
      }
    ]
  }
}
```

**Response:**

```json
{
  "variants": [
    {
      "chromosome": "2",
      "position": 25234374,
      "referenceAllele": "C",
      "alternateAllele": "T",
      "gene": "DNMT3A",
      "vaf": 0.05,
      "altReads": 0
    },
    {
      "chromosome": "4",
      "position": 105235000,
      "referenceAllele": "A",
      "alternateAllele": "G",
      "gene": "TET2",
      "vaf": 0.02,
      "altReads": 0
    }
  ]
}
```

TestSpec D126 (ONCO-CHIP-001 M5): the second DNMT3A variant is below 2 %, EGFR is not a CHIP gene, and TET2 at exactly 2 % passes. `altReads` was not supplied and defaults to 0.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.
- Genovese, G. et al. (2014). Clonal hematopoiesis and blood-cancer risk inferred from blood DNA sequence. *New England Journal of Medicine* 371(26):2477-2487.
- Bolton, K. L. et al. (2020). Cancer therapy shapes the fitness landscape of clonal hematopoiesis. *Nature Genetics* 52(11):1219-1226.

## See Also

- [is_canonical_chip_gene](is_canonical_chip_gene.md)
- [filter_chip](filter_chip.md)
- [identify_who_chip_drivers](identify_who_chip_drivers.md)
