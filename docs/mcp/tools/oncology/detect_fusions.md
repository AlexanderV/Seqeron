# detect_fusions

Select the fusion candidates that pass the STAR-Fusion support thresholds.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_fusions` |
| **Title** | Oncology — Detect Fusions |
| **Method ID** | `OncologyAnalyzer.DetectFusions` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectFusions` |
| **Backing unit** | ONCO-FUSION-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Keeps the candidates that satisfy the STAR-Fusion support rule: the junction (split) reads must reach `minJunctionReads` and the total supporting fragments `minSumFrags`; a candidate with no junction read at all is admitted only when its spanning fragments reach `minSpanningFragsOnly`. The library defaults are the STAR-Fusion constants `MIN_JUNCTION_READS` 1, `MIN_SUM_FRAGS` 2 and `MIN_SPANNING_FRAGS_ONLY` 5.

The calls are returned in input order; `junctionReads` of a call is `split_reads1 + split_reads2` and `totalSupport` adds the discordant mates.

## Core Documentation Reference

- MCP binding: [OncologyTools.Fusions.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Fusions.cs) (`OncologyTools.DetectFusions`)
- Library member: [OncologyAnalyzer.Fusions.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs) (`OncologyAnalyzer.DetectFusions`)
- Algorithm doc: [Fusion_Gene_Detection.md](../../../algorithms/Oncology/Fusion_Gene_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-FUSION-001-Evidence.md](../../../Evidence/ONCO-FUSION-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S068 / D068 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `candidates` | array | Yes | The fusion candidates with their partner genes and supporting-read counts. |
| `minJunctionReads` | integer | No | Junction (split) reads a call needs (>= 0); library default 1 (STAR-Fusion MIN_JUNCTION_READS). |
| `minSumFrags` | integer | No | Total supporting fragments a call needs (>= 0); library default 2 (STAR-Fusion MIN_SUM_FRAGS). |
| `minSpanningFragsOnly` | integer | No | Spanning fragments a call with no junction read needs (>= 0); library default 5 (STAR-Fusion MIN_SPANNING_FRAGS_ONLY). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | array | The candidates that pass the detection thresholds, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A threshold is negative, a partner gene symbol is empty, or a supporting-read count is negative. |
| 1001 | The candidate list is missing. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: EML4::ALK detected, NCOA4::RET rejected

**User Prompt:**
> Which of these two fusion candidates pass the STAR-Fusion thresholds?

**Expected Tool Call:**

```json
{
  "tool": "detect_fusions",
  "arguments": {
    "candidates": [
      {
        "gene5Prime": "EML4",
        "gene3Prime": "ALK",
        "splitReads5Prime": 3,
        "splitReads3Prime": 2,
        "discordantMates": 4
      },
      {
        "gene5Prime": "NCOA4",
        "gene3Prime": "RET",
        "splitReads5Prime": 0,
        "splitReads3Prime": 0,
        "discordantMates": 4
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
      "gene5Prime": "EML4",
      "gene3Prime": "ALK",
      "junctionReads": 5,
      "discordantMates": 4,
      "totalSupport": 9,
      "readingFrame": "Unknown",
      "isReadThrough": false
    }
  ]
}
```

TestSpec D068 (ONCO-FUSION-001 M1 / M3): EML4::ALK has 5 junction reads and total support 9; NCOA4::RET has no junction read and only 4 spanning fragments, below `MIN_SPANNING_FRAGS_ONLY` = 5. The reading frame is not derivable from read counts alone, so a detection reports `Unknown` until `analyze_fusion_breakpoint` is run.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Haas, B. J. et al. (2019). Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly-based methods. *Genome Biology* 20:213.
- Uhrig, S. et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448-460.

## See Also

- [fusion_total_support](fusion_total_support.md)
- [match_known_fusions](match_known_fusions.md)
- [analyze_fusion_breakpoint](analyze_fusion_breakpoint.md)
