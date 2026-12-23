# log2_ratio_to_copy_number

Convert a segment log2 copy-ratio into an absolute copy number.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `log2_ratio_to_copy_number` |
| **Title** | Oncology — Log2 Ratio to Copy Number |
| **Method ID** | `OncologyAnalyzer.Log2RatioToCopyNumber` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.Log2RatioToCopyNumber` |
| **Backing unit** | ONCO-CNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Inverts the log2 copy-ratio of a segment back to an absolute copy number. Without a purity the plain CNVkit conversion `ploidy x 2^log2` is used; with one the normal-cell admixture is divided out first, so the number refers to the tumour cells rather than to the mixture.

The result is a continuous copy number, not an integer state: `call_copy_number` applies the threshold ladder.

`ploidy` must be positive and `purity`, when given, in (0, 1].

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.Log2RatioToCopyNumber`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.Log2RatioToCopyNumber`)
- Algorithm doc: [Copy_Number_Alteration_Classification.md](../../../algorithms/Oncology/Copy_Number_Alteration_Classification.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-001-Evidence.md](../../../Evidence/ONCO-CNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S146 / D146 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `log2Ratio` | number | Yes | Mean log2 copy-ratio of the segment (finite). |
| `ploidy` | number | No | Reference ploidy of the sample (> 0); library default 2.0. |
| `purity` | number | No | Optional tumour purity in (0, 1]; omit for the uncorrected conversion. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `absoluteCopyNumber` | number | The continuous absolute copy number of the segment. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The log2 ratio is not finite. |
| 1001 | The ploidy is not positive, or the purity is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A log2 ratio of 1.0 in a diploid sample

**User Prompt:**
> What absolute copy number does a log2 ratio of 1.0 mean at ploidy 2?

**Expected Tool Call:**

```json
{
  "tool": "log2_ratio_to_copy_number",
  "arguments": {
    "log2Ratio": 1.0,
    "ploidy": 2
  }
}
```

**Response:**

```json
{
  "absoluteCopyNumber": 4.0
}
```

TestSpec D146 (ONCO-CNA-001 M1): 2 x 2^1 = 4, a doubling of the diploid baseline.

### Example 2: A neutral segment

**Expected Tool Call:**

```json
{
  "tool": "log2_ratio_to_copy_number",
  "arguments": {
    "log2Ratio": 0.0,
    "ploidy": 2
  }
}
```

**Response:**

```json
{
  "absoluteCopyNumber": 2.0
}
```

TestSpec D146 (ONCO-CNA-001 M2).

### Example 3: A single-copy loss

**Expected Tool Call:**

```json
{
  "tool": "log2_ratio_to_copy_number",
  "arguments": {
    "log2Ratio": -1.0,
    "ploidy": 2
  }
}
```

**Response:**

```json
{
  "absoluteCopyNumber": 1.0
}
```

TestSpec D146 (ONCO-CNA-001 M3).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Talevich, E. et al. (2016). CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Computational Biology* 12(4):e1004873.

## See Also

- [call_copy_number](call_copy_number.md)
- [classify_copy_numbers](classify_copy_numbers.md)
