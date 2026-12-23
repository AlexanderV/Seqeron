# match_known_fusions

Look a called fusion up in a caller-supplied catalogue of known fusions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `match_known_fusions` |
| **Title** | Oncology — Match Known Fusions |
| **Method ID** | `OncologyAnalyzer.MatchKnownFusions` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.MatchKnownFusions` |
| **Backing unit** | ONCO-FUSION-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Derives the call's HGNC designation from its partner genes, order and read-through flag and looks that key up in the catalogue the caller supplies. The catalogue is data, not a bundled database: the tool does not ship a fusion knowledge base.

The reciprocal designation is a different fusion and is **not** tried, unless `orientationAmbiguous` is true - the case where the sequencing could not resolve which partner is 5'. A match found only under the reciprocal key is reported with `isReciprocalMatch` true.

`annotation` is always present in the result and is `null` when there is no match.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.MatchKnownFusions`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.MatchKnownFusions`)
- Algorithm doc: [Known_Fusion_Database_Lookup.md](../../../algorithms/Oncology/Known_Fusion_Database_Lookup.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-002-Evidence.md](../../../Evidence/ONCO-FUSION-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S150 / D150 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fusion` | object | Yes | The called fusion; its partner genes, order and read-through flag determine the designation. |
| `knownFusions` | object | Yes | The caller's catalogue: each key an HGNC designation such as "EML4::ALK", each value its annotation. |
| `orientationAmbiguous` | boolean | No | true: the sequencing could not resolve which partner is 5', so the reciprocal designation is tried as well and a match there is reported as reciprocal. false (default): the orientation is trusted. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `designation` | string | The HGNC designation of the call. |
| `isKnown` | boolean | Whether the designation is in the supplied catalogue. |
| `annotation` | string \| null | The catalogue annotation, or null when there is no match. |
| `isReciprocalMatch` | boolean | Whether the match was found only under the reciprocal orientation. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The call or the catalogue is missing, a partner gene symbol is empty, or a read count is negative. |
| 1001 | Unknown reading-frame name; the allowed names are listed in the message. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: EML4::ALK is in the catalogue

**User Prompt:**
> Is my EML4-ALK call a known fusion? My catalogue lists EML4::ALK as an NSCLC driver.

**Expected Tool Call:**

```json
{
  "tool": "match_known_fusions",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "junctionReads": 5,
      "discordantMates": 4,
      "totalSupport": 9,
      "readingFrame": "InFrame"
    },
    "knownFusions": {
      "EML4::ALK": "NSCLC driver"
    }
  }
}
```

**Response:**

```json
{
  "designation": "EML4::ALK",
  "isKnown": true,
  "annotation": "NSCLC driver",
  "isReciprocalMatch": false
}
```

TestSpec D150 (ONCO-FUSION-002 M3).

### Example 2: The reciprocal key does not match

**Expected Tool Call:**

```json
{
  "tool": "match_known_fusions",
  "arguments": {
    "fusion": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "junctionReads": 5,
      "discordantMates": 4,
      "totalSupport": 9,
      "readingFrame": "InFrame"
    },
    "knownFusions": {
      "ALK::EML4": "reciprocal"
    }
  }
}
```

**Response:**

```json
{
  "designation": "EML4::ALK",
  "isKnown": false,
  "annotation": null,
  "isReciprocalMatch": false
}
```

TestSpec D150 (ONCO-FUSION-002 M4): `ALK::EML4` is a different fusion. Set `orientationAmbiguous` to true to accept it as a reciprocal match.

## Performance

- **Time Complexity:** O(1) lookups in the supplied catalogue
- **Space Complexity:** O(1)

## References

- Bruford, E. A. et al. (2021). HUGO Gene Nomenclature Committee (HGNC) recommendations for the designation of gene fusions. *Leukemia* 35(11):3040-3043.

## See Also

- [fusion_annotation](fusion_annotation.md)
- [detect_fusions](detect_fusions.md)
