# filter_chip

Remove clonal-haematopoiesis variants from a plasma call set using matched white blood cells.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `filter_chip` |
| **Title** | Oncology — Filter CHIP Variants |
| **Method ID** | `OncologyAnalyzer.FilterCHIP` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.FilterChip` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The plasma-call-set filter: variants that the matched white-blood-cell sample also supports with at least `minWbcAltReads` mutant reads are removed, as are variants that meet the CHIP panel and allele-fraction criteria. What remains is the tumour-derived call set.

The white-blood-cell evidence is carried in the `altReads` of the WBC call-set rows, matched by chromosome, position and alleles.

This is the practical reason a plasma assay sequences white blood cells at all: without that matched sample a DNMT3A clone is indistinguishable from a tumour mutation.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.FilterChip`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.FilterCHIP`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S100 / D100 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | The plasma call set to filter. |
| `whiteBloodCellVariants` | array | Yes | The matched white-blood-cell call set; its altReads carry the WBC evidence. |
| `chipGenes` | array | No | Optional gene panel that REPLACES the bundled one; omit for the bundled panel. An empty panel is rejected. |
| `minVaf` | number | No | Minimum allele fraction of a CHIP variant, in (0, 1]; library default 0.02. |
| `minWbcAltReads` | integer | No | Minimum white-blood-cell mutant reads that make a locus WBC-positive (>= 1); library default 1. |
| `isMale` | boolean | No | true applies the doubled threshold to X-linked genes; library default false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | The plasma variants that survive the filter, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fraction in [0, 1] is required, or a read count is negative. |
| 1001 | The minimum WBC mutant reads is below 1, or a replacement gene panel names no gene. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A KRAS call matched in white blood cells is dropped

**User Prompt:**
> Filter clonal haematopoiesis out of this plasma call set using the matched WBC calls.

**Expected Tool Call:**

```json
{
  "tool": "filter_chip",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr7",
        "position": 55191822,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "EGFR",
        "vaf": 0.3,
        "altReads": 300
      },
      {
        "chromosome": "chr12",
        "position": 25245350,
        "referenceAllele": "C",
        "alternateAllele": "A",
        "gene": "KRAS",
        "vaf": 0.2,
        "altReads": 300
      }
    ],
    "whiteBloodCellVariants": [
      {
        "chromosome": "chr12",
        "position": 25245350,
        "referenceAllele": "C",
        "alternateAllele": "A",
        "gene": "KRAS",
        "vaf": 0.18,
        "altReads": 300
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
      "chromosome": "chr7",
      "position": 55191822,
      "referenceAllele": "C",
      "alternateAllele": "T",
      "gene": "EGFR",
      "vaf": 0.3,
      "altReads": 300
    }
  ]
}
```

TestSpec D100 (ONCO-CHIP-001 M7): the KRAS locus carries 300 mutant reads in the white blood cells, so it is haematopoietic; the EGFR call has no WBC support and survives.

## Performance

- **Time Complexity:** O(variants + wbc)
- **Space Complexity:** O(variants)

## References

- Bolton, K. L. et al. (2020). Cancer therapy shapes the fitness landscape of clonal hematopoiesis. *Nature Genetics* 52(11):1219-1226.
- Razavi, P. et al. (2019). High-intensity sequencing reveals the sources of plasma circulating cell-free DNA variants. *Nature Medicine* 25(12):1928-1937.
- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.

## See Also

- [identify_chip_variants](identify_chip_variants.md)
- [call_variant_origin](call_variant_origin.md)
- [call_cfdna_variant_origin](call_cfdna_variant_origin.md)
