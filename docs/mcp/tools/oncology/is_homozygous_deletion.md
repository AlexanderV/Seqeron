# is_homozygous_deletion

Whether a segment is a homozygous (zero-copy) deletion.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `is_homozygous_deletion` |
| **Title** | Oncology — Is Homozygous Deletion |
| **Method ID** | `OncologyAnalyzer.IsHomozygousDeletion` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IsHomozygousDeletion` |
| **Backing unit** | ONCO-CNA-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Calls the segment's copy number on the threshold ladder and reports whether it is 0. The default ladder is CNVkit's, so the test is `log2Ratio < -1.1` unless a ladder, ploidy or purity is supplied.

The segment's arm and coordinates are carried for consistency with the other segment tools; only the log2 ratio takes part in the decision.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IsHomozygousDeletion`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IsHomozygousDeletion`)
- Algorithm doc: [Homozygous_Deletion_Detection.md](../../../algorithms/Oncology/Homozygous_Deletion_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-003-Evidence.md](../../../Evidence/ONCO-CNA-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S139 / D139 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segment` | object | Yes | The segment with its arm, coordinates, arm length and mean log2 ratio. |
| `thresholds` | array | No | Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7. |
| `ploidy` | number | No | Reference ploidy of the sample (> 0); library default 2.0. |
| `purity` | number | No | Optional tumour purity in (0, 1]; omit for the uncorrected call. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isHomozygousDeletion` | boolean | Whether the segment is called at copy number 0. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The segment end is not above its start, or the arm length is not positive. |
| 1001 | A threshold is not finite or they are not ascending, the ploidy is not positive, or the purity is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A 9p segment at log2 -2.0

**User Prompt:**
> Is a segment on 9p with log2 ratio -2.0 a homozygous deletion?

**Expected Tool Call:**

```json
{
  "tool": "is_homozygous_deletion",
  "arguments": {
    "segment": {
      "arm": "9p",
      "start": 0,
      "end": 500000,
      "armLength": 1000000,
      "log2Ratio": -2.0
    }
  }
}
```

**Response:**

```json
{
  "isHomozygousDeletion": true
}
```

TestSpec D139 (ONCO-CNA-003 M1): -2.0 falls below the lowest CNVkit threshold -1.1, so the call is copy number 0.

### Example 2: A shallow loss is not homozygous

**Expected Tool Call:**

```json
{
  "tool": "is_homozygous_deletion",
  "arguments": {
    "segment": {
      "arm": "9p",
      "start": 0,
      "end": 500000,
      "armLength": 1000000,
      "log2Ratio": -0.5
    }
  }
}
```

**Response:**

```json
{
  "isHomozygousDeletion": false
}
```

TestSpec D139 (ONCO-CNA-003 M2): -0.5 is a single-copy loss, copy number 1.

## Performance

- **Time Complexity:** O(len(thresholds))
- **Space Complexity:** O(1)

## References

- Talevich, E. et al. (2016). CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Computational Biology* 12(4):e1004873.

## See Also

- [detect_homozygous_deletions](detect_homozygous_deletions.md)
- [call_copy_number](call_copy_number.md)
