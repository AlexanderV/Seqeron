# count_copy_number_state_oscillations

Count the copy-number state transitions between adjacent segments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `count_copy_number_state_oscillations` |
| **Tool Title** | Oncology — Count Copy-Number State Oscillations |
| **Method ID** | `OncologyAnalyzer.CountCopyNumberStateOscillations` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CountCopyNumberStateOscillations` |
| **Backing Unit** | ONCO-SV-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The "oscillating copy number changes" quantity of the first-pass chromothripsis screen: the number of adjacent segment pairs whose total copy number differs. For `n` segments the count lies in `[0, n - 1]`; fewer than two segments give 0.

It counts **changes**, not oscillations between two states: a monotone staircase changes at every step and scores the same as a true alternation. [`classify_complex_rearrangement`](classify_complex_rearrangement.md) adds the state-count and run-length conditions that tell the two apart.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.CountCopyNumberStateOscillations`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.CountCopyNumberStateOscillations`)
- Algorithm doc: [Complex_Rearrangement_Classification.md](../../../algorithms/Oncology/Complex_Rearrangement_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SV-001-Evidence.md](../../../Evidence/ONCO-SV-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SV-001.md](../../../../tests/TestSpecs/ONCO-SV-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `segmentCopyNumbers` | integer[] | Yes | — | Total copy number per segment in genome order (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `oscillationCount` | integer | The number of transitions between adjacent segments. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segmentCopyNumbers` is null. |
| 1001 | A copy number is negative. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A flat profile has no transitions

**User Prompt:**
> How many copy-number state changes are in 2, 2, 2, 2?

**Expected Tool Call:**

```json
{
  "tool": "count_copy_number_state_oscillations",
  "arguments": {
    "segmentCopyNumbers": [
      2,
      2,
      2,
      2
    ]
  }
}
```

**Response:**

```json
{
  "oscillationCount": 0
}
```

No adjacent pair differs (TestSpec MCP-ONCO-001 D056; Magrangeas et al. 2011).

### Example 2: A monotone rise changes at every step

**User Prompt:**
> And 2, 3, 4, 5, 6?

**Expected Tool Call:**

```json
{
  "tool": "count_copy_number_state_oscillations",
  "arguments": {
    "segmentCopyNumbers": [
      2,
      3,
      4,
      5,
      6
    ]
  }
}
```

**Response:**

```json
{
  "oscillationCount": 4
}
```

Four adjacent pairs, all different - the count is `n - 1`. The same Evidence row pins 11 segments alternating 2/1 at 10.

## Performance

- **Time Complexity:** O(segments)
- **Space Complexity:** O(1)

## References

- Magrangeas, F. et al. (2011). Chromothripsis identifies a rare and aggressive entity among newly diagnosed multiple myeloma patients. *Blood* 118(3):675-678.
- Korbel, J. O. and Campbell, P. J. (2013). Criteria for inference of chromothripsis in cancer genomes. *Cell* 152(6):1226-1236.

## See Also

[classify_complex_rearrangement](classify_complex_rearrangement.md), [test_breakpoint_clustering](test_breakpoint_clustering.md)
