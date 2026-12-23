# classify_copy_numbers

Classify many segment log2 ratios into copy numbers and named states.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_copy_numbers` |
| **Title** | Oncology — Classify Copy Numbers |
| **Method ID** | `OncologyAnalyzer.ClassifyCopyNumbers` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyCopyNumbers` |
| **Backing unit** | ONCO-CNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The batch form of `call_copy_number`: every log2 ratio is converted to a continuous copy number, placed on the threshold ladder and labelled with the state name that corresponds to its integer copy number. The calls come back in input order.

Every input value must be a finite measurement; a non-finite entry is rejected rather than silently skipped.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.ClassifyCopyNumbers`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.ClassifyCopyNumbers`)
- Algorithm doc: [Copy_Number_Alteration_Classification.md](../../../algorithms/Oncology/Copy_Number_Alteration_Classification.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-001-Evidence.md](../../../Evidence/ONCO-CNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S042 / D042 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `log2Ratios` | array | Yes | Mean log2 copy-ratios of the segments; every value must be a finite measurement. |
| `thresholds` | array | No | Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7. |
| `ploidy` | number | No | Reference ploidy of the sample (> 0); library default 2.0. |
| `purity` | number | No | Optional tumour purity in (0, 1]; omit for the uncorrected calls. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | array | One call per input ratio, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A log2 ratio or a threshold is not finite, or the thresholds are not ascending. |
| 1001 | The ploidy is not positive, or the purity is outside (0, 1]. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A deletion, a loss, a neutral segment and a gain

**User Prompt:**
> Classify these segment log2 ratios: -2.0, -1.0, 0.0 and 0.5849625.

**Expected Tool Call:**

```json
{
  "tool": "classify_copy_numbers",
  "arguments": {
    "log2Ratios": [
      -2.0,
      -1.0,
      0.0,
      0.5849625
    ]
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "log2Ratio": -2.0,
      "absoluteCopyNumber": 0.5,
      "integerCopyNumber": 0,
      "state": "DeepDeletion"
    },
    {
      "log2Ratio": -1.0,
      "absoluteCopyNumber": 1.0,
      "integerCopyNumber": 1,
      "state": "Loss"
    },
    {
      "log2Ratio": 0.0,
      "absoluteCopyNumber": 2.0,
      "integerCopyNumber": 2,
      "state": "Neutral"
    },
    {
      "log2Ratio": 0.5849625,
      "absoluteCopyNumber": 2.999999998500398,
      "integerCopyNumber": 3,
      "state": "Gain"
    }
  ]
}
```

TestSpec D042 (ONCO-CNA-001 M8): the four states of the default CNVkit ladder. The absolute copy number stays continuous (2.9999999985 rather than 3) because log2(1.5) is given to seven decimals.

## Performance

- **Time Complexity:** O(n x len(thresholds))
- **Space Complexity:** O(n)

## References

- Talevich, E. et al. (2016). CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Computational Biology* 12(4):e1004873.

## See Also

- [call_copy_number](call_copy_number.md)
- [log2_ratio_to_copy_number](log2_ratio_to_copy_number.md)
