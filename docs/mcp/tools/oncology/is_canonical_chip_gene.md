# is_canonical_chip_gene

Whether a gene symbol is in the canonical clonal-haematopoiesis gene panel.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_canonical_chip_gene` |
| **Title** | Oncology — Is Canonical CHIP Gene |
| **Method ID** | `OncologyAnalyzer.IsCanonicalCHIPGene` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsCanonicalChipGene` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Membership test against the bundled CHIP gene panel. The comparison ignores letter case, so `asxl1` and `ASXL1` are the same gene.

A null or empty symbol is **not** an error: it is simply not a CHIP gene, which lets a call set with unannotated rows be screened without pre-filtering.

A caller-supplied `chipGenes` panel **replaces** the bundled one rather than extending it; an empty panel is rejected, since it would make every variant a non-CHIP variant.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IsCanonicalChipGene`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IsCanonicalCHIPGene`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S136 / D136 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `gene` | string | Yes | HGNC gene symbol to test; a missing or empty symbol simply is not a CHIP gene. |
| `chipGenes` | array | No | Optional gene panel that REPLACES the bundled one (it does not extend it); omit for the bundled panel. An empty panel is rejected. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isCanonicalChipGene` | boolean | Whether the symbol is in the panel. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A replacement gene panel must name at least one gene; omit it for the bundled panel. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: ASXL1 is a CHIP gene

**User Prompt:**
> Is ASXL1 a canonical CHIP gene?

**Expected Tool Call:**

```json
{
  "tool": "is_canonical_chip_gene",
  "arguments": {
    "gene": "ASXL1"
  }
}
```

**Response:**

```json
{
  "isCanonicalChipGene": true
}
```

TestSpec D136 (ONCO-CHIP-001 M1): `asxl1` in any letter case gives the same answer.

### Example 2: EGFR is not

**Expected Tool Call:**

```json
{
  "tool": "is_canonical_chip_gene",
  "arguments": {
    "gene": "EGFR"
  }
}
```

**Response:**

```json
{
  "isCanonicalChipGene": false
}
```

TestSpec D136 (ONCO-CHIP-001 M2): a solid-tumour oncogene is not in the haematopoietic panel.

### Example 3: A replacement panel

**Expected Tool Call:**

```json
{
  "tool": "is_canonical_chip_gene",
  "arguments": {
    "gene": "EGFR",
    "chipGenes": [
      "EGFR"
    ]
  }
}
```

**Response:**

```json
{
  "isCanonicalChipGene": true
}
```

TestSpec D136 (ONCO-CHIP-001 M3): the supplied panel replaces the bundled one, so EGFR is now the only CHIP gene and ASXL1 would no longer be one.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Genovese, G. et al. (2014). Clonal hematopoiesis and blood-cancer risk inferred from blood DNA sequence. *New England Journal of Medicine* 371(26):2477-2487.
- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.

## See Also

- [identify_chip_variants](identify_chip_variants.md)
- [filter_chip](filter_chip.md)
