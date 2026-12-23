# detect_homozygous_deletions

Select the homozygous deletions from a segmentation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_homozygous_deletions` |
| **Title** | Oncology — Detect Homozygous Deletions |
| **Method ID** | `OncologyAnalyzer.DetectHomozygousDeletions` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectHomozygousDeletions` |
| **Backing unit** | ONCO-CNA-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The batch form of `is_homozygous_deletion`: the passing segments are returned in input order, unchanged.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.DetectHomozygousDeletions`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DetectHomozygousDeletions`)
- Algorithm doc: [Homozygous_Deletion_Detection.md](../../../algorithms/Oncology/Homozygous_Deletion_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-003-Evidence.md](../../../Evidence/ONCO-CNA-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S070 / D070 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | The copy-number segments to screen, each with its arm, coordinates, arm length and mean log2 ratio. |
| `thresholds` | array | No | Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7. |
| `ploidy` | number | No | Reference ploidy of the sample (> 0); library default 2.0. |
| `purity` | number | No | Optional tumour purity in (0, 1]; omit for the uncorrected calls. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments` | array | The segments called at copy number 0, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A segment end is not above its start, or an arm length is not positive. |
| 1001 | A threshold is not finite or they are not ascending, the ploidy is not positive, or the purity is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One zero-copy segment among five

**User Prompt:**
> Which of these segments are homozygously deleted?

**Expected Tool Call:**

```json
{
  "tool": "detect_homozygous_deletions",
  "arguments": {
    "segments": [
      {
        "arm": "9p",
        "start": 0,
        "end": 100000,
        "armLength": 1000000,
        "log2Ratio": -2.0
      },
      {
        "arm": "9p",
        "start": 100000,
        "end": 200000,
        "armLength": 1000000,
        "log2Ratio": -0.5
      },
      {
        "arm": "9p",
        "start": 200000,
        "end": 300000,
        "armLength": 1000000,
        "log2Ratio": 0.0
      },
      {
        "arm": "9p",
        "start": 300000,
        "end": 400000,
        "armLength": 1000000,
        "log2Ratio": 0.5
      },
      {
        "arm": "9p",
        "start": 400000,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": 1.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "segments": [
    {
      "arm": "9p",
      "start": 0,
      "end": 100000,
      "armLength": 1000000,
      "log2Ratio": -2.0
    }
  ]
}
```

TestSpec D070 (ONCO-CNA-003 M3): only the -2.0 segment is called at copy number 0.

## Performance

- **Time Complexity:** O(n x len(thresholds))
- **Space Complexity:** O(n)

## References

- Talevich, E. et al. (2016). CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Computational Biology* 12(4):e1004873.

## See Also

- [is_homozygous_deletion](is_homozygous_deletion.md)
- [identify_deleted_tumor_suppressors_by_arm](identify_deleted_tumor_suppressors_by_arm.md)
