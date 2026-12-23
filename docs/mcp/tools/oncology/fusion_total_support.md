# fusion_total_support

Total supporting-read count of a fusion candidate (the three Arriba support columns).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `fusion_total_support` |
| **Title** | Oncology — Fusion Total Support |
| **Method ID** | `OncologyAnalyzer.ComputeTotalSupport` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.FusionTotalSupport` |
| **Backing unit** | ONCO-FUSION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Sums the three supporting-read columns of one Arriba candidate row: `split_reads1` (split reads anchored in the 5' partner), `split_reads2` (split reads anchored in the 3' partner) and `discordant_mates` (spanning fragments that cross the junction without a read that spans it). The tool shapes the argument and delegates; it computes nothing of its own.

Gene symbols must be non-empty and every read count non-negative.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.FusionTotalSupport`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.ComputeTotalSupport`)
- Algorithm doc: [Fusion_Gene_Detection.md](../../../algorithms/Oncology/Fusion_Gene_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-001-Evidence.md](../../../Evidence/ONCO-FUSION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S112 / D112 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `candidate` | object | Yes | The fusion candidate with its two partner genes and three supporting-read counts. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `totalSupport` | integer | split_reads1 + split_reads2 + discordant_mates. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A partner gene symbol is empty, or a supporting-read count is negative. |
| 1001 | The candidate is missing. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: EML4::ALK with 3 + 2 split reads and 4 discordant mates

**User Prompt:**
> How much read support does this EML4-ALK candidate have: 3 and 2 split reads and 4 discordant mates?

**Expected Tool Call:**

```json
{
  "tool": "fusion_total_support",
  "arguments": {
    "candidate": {
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "splitReads5Prime": 3,
      "splitReads3Prime": 2,
      "discordantMates": 4
    }
  }
}
```

**Response:**

```json
{
  "totalSupport": 9
}
```

3 + 2 + 4 = 9 supporting reads (TestSpec MCP-ONCO-001 D112, carried over from ONCO-FUSION-001 M1).

### Example 2: Spanning fragments only

**Expected Tool Call:**

```json
{
  "tool": "fusion_total_support",
  "arguments": {
    "candidate": {
      "gene5Prime": "NCOA4",
      "gene3Prime": "RET",
      "splitReads5Prime": 0,
      "splitReads3Prime": 0,
      "discordantMates": 4
    }
  }
}
```

**Response:**

```json
{
  "totalSupport": 4
}
```

A candidate with no junction read still has the spanning fragments as support; whether that is enough for a call is `detect_fusions`' decision.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Uhrig, S. et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448-460.

## See Also

- [detect_fusions](detect_fusions.md)
- [fusion_annotation](fusion_annotation.md)
