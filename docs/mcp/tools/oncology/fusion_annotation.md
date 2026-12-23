# fusion_annotation

HGNC designation of a gene fusion, e.g. BCR::ABL1.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `fusion_annotation` |
| **Title** | Oncology — Fusion Annotation |
| **Method ID** | `OncologyAnalyzer.GetFusionAnnotation` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.FusionAnnotation` |
| **Backing unit** | ONCO-FUSION-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Builds the HGNC fusion designation from the two partner symbols. A fusion gene is written with a double colon and the 5' (upstream) partner first, so `BCR::ABL1` and `ABL1::BCR` are different fusions. A read-through transcript is not a fusion gene under the HGNC recommendations and keeps the hyphen form (`INS-IGF2`), which `isReadThrough` selects.

Both symbols must be non-empty.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.FusionAnnotation`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.GetFusionAnnotation`)
- Algorithm doc: [Known_Fusion_Database_Lookup.md](../../../algorithms/Oncology/Known_Fusion_Database_Lookup.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-002-Evidence.md](../../../Evidence/ONCO-FUSION-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S110 / D110 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `gene5Prime` | string | Yes | 5' (upstream) partner gene symbol; non-empty. |
| `gene3Prime` | string | Yes | 3' (downstream) partner gene symbol; non-empty. |
| `isReadThrough` | boolean | No | true: the transcript is a read-through, so the hyphen designation is used (INS-IGF2); false (default): a fusion gene, designated with a double colon. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `designation` | string | The HGNC fusion designation, e.g. BCR::ABL1. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A partner gene symbol is null, empty or whitespace. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: BCR::ABL1

**User Prompt:**
> What is the HGNC designation of a fusion with BCR 5' and ABL1 3'?

**Expected Tool Call:**

```json
{
  "tool": "fusion_annotation",
  "arguments": {
    "gene5Prime": "BCR",
    "gene3Prime": "ABL1"
  }
}
```

**Response:**

```json
{
  "designation": "BCR::ABL1"
}
```

TestSpec D110 (ONCO-FUSION-002 M1).

### Example 2: The reciprocal orientation is a different designation

**Expected Tool Call:**

```json
{
  "tool": "fusion_annotation",
  "arguments": {
    "gene5Prime": "ABL1",
    "gene3Prime": "BCR"
  }
}
```

**Response:**

```json
{
  "designation": "ABL1::BCR"
}
```

TestSpec D110 (ONCO-FUSION-002 M2): the 5' partner comes first, so the order is part of the identity.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Bruford, E. A. et al. (2021). HUGO Gene Nomenclature Committee (HGNC) recommendations for the designation of gene fusions. *Leukemia* 35(11):3040-3043.

## See Also

- [match_known_fusions](match_known_fusions.md)
- [detect_fusions](detect_fusions.md)
