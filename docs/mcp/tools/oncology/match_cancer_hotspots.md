# match_cancer_hotspots

Test a mutation against a caller-supplied cancer-hotspot set.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `match_cancer_hotspots` |
| **Title** | Oncology — Match Cancer Hotspots |
| **Method ID** | `OncologyAnalyzer.MatchCancerHotspots` |
| **Binding** | `OncologyTools.MatchCancerHotspots` |
| **Backing unit** | ONCO-DRIVER-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

A hotspot is the pair (gene, codon): a mutation in a hotspot gene at another codon does not match, and the same codon in another gene does not match either. The hotspot set is supplied by the caller — this server bundles no hotspot catalogue. TestSpec D149 pins a variant at a (gene, position) in the set to `true`.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.MatchCancerHotspots`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.MatchCancerHotspots`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S149 / D149)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutation` | object | Yes | The mutation to test, with its gene and 1-based codon position. |
| `knownHotspots` | object[] | Yes | The caller-supplied hotspot set, each entry a gene and a codon position. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isHotspot` | boolean | Whether the (gene, codon) pair is in the supplied hotspot set. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mutation or hotspot set; null entry; an empty gene symbol; a protein position of zero or less; an unknown consequence name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Mutation on a listed hotspot (TestSpec D149)

**User Prompt:**
> Is BRAF codon 600 a known hotspot in this list?

**Expected Tool Call:**

```json
{
  "tool": "match_cancer_hotspots",
  "arguments": {
    "mutation": {
      "gene": "BRAF",
      "proteinPosition": 600,
      "consequence": "Missense"
    },
    "knownHotspots": [
      {
        "gene": "BRAF",
        "proteinPosition": 600
      },
      {
        "gene": "KRAS",
        "proteinPosition": 12
      }
    ]
  }
}
```

**Response:**

```json
{
  "isHotspot": true
}
```

### Example 2: Right gene, wrong codon

**Expected Tool Call:**

```json
{
  "tool": "match_cancer_hotspots",
  "arguments": {
    "mutation": {
      "gene": "BRAF",
      "proteinPosition": 601,
      "consequence": "Missense"
    },
    "knownHotspots": [
      {
        "gene": "BRAF",
        "proteinPosition": 600
      }
    ]
  }
}
```

**Response:**

```json
{
  "isHotspot": false
}
```

The gene alone does not match: the codon must match too.

## Performance

- **Time Complexity:** O(h) to build the set, O(1) to test
- **Space Complexity:** O(h)

## References

- Chang, M. T. et al. (2016). Identifying recurrent mutations in cancer reveals widespread lineage diversity and mutational specificity. *Nature Biotechnology* 34(2):155-163.

## See Also

- [identify_driver_mutations](identify_driver_mutations.md), [classify_gene](classify_gene.md)
