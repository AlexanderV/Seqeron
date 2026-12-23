# clone_shannon_diversity

Shannon diversity of the clone fractions of a tumour.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `clone_shannon_diversity` |
| **Title** | Oncology — Clone Shannon Diversity |
| **Method ID** | `OncologyAnalyzer.CloneShannonDiversity` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CloneShannonDiversity` |
| **Backing unit** | ONCO-HETERO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the Shannon index to the clone composition of a tumour. The fractions are renormalised to sum to 1 first, so they need not be supplied normalised, and clones with a fraction of 0 contribute nothing (the limit of p ln p as p goes to 0).

A single clone scores 0; k clones of equal size score ln k, the maximum for k clones.

At least one fraction must be positive.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.CloneShannonDiversity`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.CloneShannonDiversity`)
- Algorithm doc: [Tumor_Heterogeneity_Analysis.md](../../../algorithms/Oncology/Tumor_Heterogeneity_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HETERO-001-Evidence.md](../../../Evidence/ONCO-HETERO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S053 / D053 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cloneFractions` | array | Yes | Clone fractions, each in [0, 1]; they need not sum to 1, but at least one must be positive. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `shannonDiversity` | number | The Shannon diversity in nats. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A fraction is outside [0, 1], or no fraction is positive. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Three clones at 0.6, 0.3 and 0.1

**User Prompt:**
> Shannon diversity of clones at 60 %, 30 % and 10 %?

**Expected Tool Call:**

```json
{
  "tool": "clone_shannon_diversity",
  "arguments": {
    "cloneFractions": [
      0.6,
      0.3,
      0.1
    ]
  }
}
```

**Response:**

```json
{
  "shannonDiversity": 0.8979457248567798
}
```

TestSpec D053 (ONCO-HETERO-001 M3).

### Example 2: Unnormalised fractions are renormalised

**Expected Tool Call:**

```json
{
  "tool": "clone_shannon_diversity",
  "arguments": {
    "cloneFractions": [
      0.2,
      0.1,
      0.05
    ]
  }
}
```

**Response:**

```json
{
  "shannonDiversity": 0.9556998911125343
}
```

TestSpec D053 (ONCO-HETERO-001 M6): the three fractions sum to 0.35 and are rescaled before the index is taken, so they give the same diversity as 4/7, 2/7, 1/7.

### Example 3: A single clone has no diversity

**Expected Tool Call:**

```json
{
  "tool": "clone_shannon_diversity",
  "arguments": {
    "cloneFractions": [
      1.0
    ]
  }
}
```

**Response:**

```json
{
  "shannonDiversity": 0.0
}
```

TestSpec D053 (ONCO-HETERO-001 B1).

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Martinez, P. et al. (2017). Dissecting the evolutionary landscape of intratumour heterogeneity. *Annals of Oncology* 28(2):288-294.

## See Also

- [analyze_heterogeneity](analyze_heterogeneity.md)
- [infer_subclones](infer_subclones.md)
