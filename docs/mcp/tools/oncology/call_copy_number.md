# call_copy_number

Integer copy-number state of a segment from the CNVkit threshold ladder.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `call_copy_number` |
| **Title** | Oncology — Call Copy Number |
| **Method ID** | `OncologyAnalyzer.CallCopyNumber` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CallCopyNumber` |
| **Backing unit** | ONCO-CNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Places the segment's log2 ratio on an ascending ladder of thresholds and reports the integer copy number of the band it falls in. The default ladder is CNVkit's `--method threshold` default (-1.1, -0.25, 0.2, 0.7), which maps to the states 0, 1, 2, 3 and 4 or more.

A caller-supplied ladder replaces the default and must be strictly ascending.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.CallCopyNumber`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.CallCopyNumber`)
- Algorithm doc: [Copy_Number_Alteration_Classification.md](../../../algorithms/Oncology/Copy_Number_Alteration_Classification.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-001-Evidence.md](../../../Evidence/ONCO-CNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S029 / D029 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `log2Ratio` | number | Yes | Mean log2 copy-ratio of the segment (finite). |
| `thresholds` | array | No | Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7. |
| `ploidy` | number | No | Reference ploidy of the sample (> 0); library default 2.0. |
| `purity` | number | No | Optional tumour purity in (0, 1]; omit for the uncorrected call. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `integerCopyNumber` | integer | The integer copy-number state of the segment. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The log2 ratio or a threshold is not finite, or the thresholds are not ascending. |
| 1001 | The ploidy is not positive, or the purity is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A homozygous deletion

**User Prompt:**
> What copy-number state is a log2 ratio of -2.0?

**Expected Tool Call:**

```json
{
  "tool": "call_copy_number",
  "arguments": {
    "log2Ratio": -2.0
  }
}
```

**Response:**

```json
{
  "integerCopyNumber": 0
}
```

TestSpec D029 (ONCO-CNA-001 M4): below the lowest CNVkit threshold -1.1.

### Example 2: A single-copy loss

**Expected Tool Call:**

```json
{
  "tool": "call_copy_number",
  "arguments": {
    "log2Ratio": -1.0
  }
}
```

**Response:**

```json
{
  "integerCopyNumber": 1
}
```

TestSpec D029 (ONCO-CNA-001 M5): between -1.1 and -0.25.

### Example 3: A gain

**Expected Tool Call:**

```json
{
  "tool": "call_copy_number",
  "arguments": {
    "log2Ratio": 0.5849625
  }
}
```

**Response:**

```json
{
  "integerCopyNumber": 3
}
```

TestSpec D029 (ONCO-CNA-001 M7): log2(1.5) sits between 0.2 and 0.7, i.e. three copies.

## Performance

- **Time Complexity:** O(len(thresholds))
- **Space Complexity:** O(1)

## References

- Talevich, E. et al. (2016). CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Computational Biology* 12(4):e1004873.

## See Also

- [classify_copy_numbers](classify_copy_numbers.md)
- [log2_ratio_to_copy_number](log2_ratio_to_copy_number.md)
