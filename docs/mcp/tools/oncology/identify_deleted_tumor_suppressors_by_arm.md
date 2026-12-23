# identify_deleted_tumor_suppressors_by_arm

Recurrently deleted tumour suppressors on the arms of the supplied deletions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_deleted_tumor_suppressors_by_arm` |
| **Title** | Oncology — Identify Deleted Tumour Suppressors by Arm |
| **Method ID** | `OncologyAnalyzer.IdentifyDeletedTumorSuppressors` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyDeletedTumorSuppressorsByArm` |
| **Backing unit** | ONCO-CNA-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The deletion counterpart of `identify_amplified_oncogenes_by_arm`: the arm of every supplied deletion is looked up in the bundled table of recurrently deleted tumour suppressors and the distinct symbols are returned. An arm without a listed suppressor contributes nothing.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.IdentifyDeletedTumorSuppressorsByArm`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.IdentifyDeletedTumorSuppressors`)
- Algorithm doc: [Homozygous_Deletion_Detection.md](../../../algorithms/Oncology/Homozygous_Deletion_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-003-Evidence.md](../../../Evidence/ONCO-CNA-003-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S134 / D134 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `deletions` | array | Yes | The deleted segments, each naming the chromosome arm it falls on, e.g. 17p. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genes` | array | The tumour-suppressor symbols of the arms concerned. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A segment end is not above its start, or an arm length is not positive. |
| 1001 | The segment list is missing. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: 17p carries TP53

**User Prompt:**
> Which tumour suppressor does a 17p deletion implicate?

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_arm",
  "arguments": {
    "deletions": [
      {
        "arm": "17p",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": -2.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "TP53"
  ]
}
```

TestSpec D134 (ONCO-CNA-003 M4).

### Example 2: 13q carries two suppressors

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_arm",
  "arguments": {
    "deletions": [
      {
        "arm": "13q",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": -2.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": [
    "RB1",
    "BRCA2"
  ]
}
```

TestSpec D134 (ONCO-CNA-003 M4).

### Example 3: An arm with no listed suppressor

**Expected Tool Call:**

```json
{
  "tool": "identify_deleted_tumor_suppressors_by_arm",
  "arguments": {
    "deletions": [
      {
        "arm": "1p",
        "start": 0,
        "end": 500000,
        "armLength": 1000000,
        "log2Ratio": -2.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "genes": []
}
```

TestSpec D134 (ONCO-CNA-003 B1).

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(k)

## References

- Beroukhim, R. et al. (2010). The landscape of somatic copy-number alteration across human cancers. *Nature* 463(7283):899-905.

## See Also

- [identify_deleted_tumor_suppressors_by_region](identify_deleted_tumor_suppressors_by_region.md)
- [detect_homozygous_deletions](detect_homozygous_deletions.md)
