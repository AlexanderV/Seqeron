# classify_complex_rearrangement

First-pass chromothripsis screen of a segment profile and its SV burden.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_complex_rearrangement` |
| **Tool Title** | Oncology — Classify Complex Rearrangement |
| **Method ID** | `OncologyAnalyzer.ClassifyComplexRearrangement` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyComplexRearrangement` |
| **Backing Unit** | ONCO-SV-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The copy-number-only screen, for a region of which only the profile and the clustered-SV count are known. All four conditions must hold for a `Chromothripsis` call: at least **10** copy-number changes (Magrangeas et al. 2011), **2 to 3** distinct states (Korbel & Campbell 2013), a confidence other than `None`, and an SV burden of at least **6** (Cortes-Ciriano et al. 2020). Otherwise the type is `NotComplex`.

The confidence is the Cortes-Ciriano tier of the **longest run of contiguous segments that alternate between two states**: at least 7 segments -> `High`, at least 4 -> `Low`, else `None`. That run is what separates a true oscillation from a repeated staircase (1, 2, 3, 1, 2, 3, ...), which changes often but does not oscillate and is therefore not called.

**This is the older, stricter screen.** When the individual SV calls are available, the published criteria also need the statistical tests on them, which this input cannot provide.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.ClassifyComplexRearrangement`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.ClassifyComplexRearrangement`)
- Algorithm doc: [Complex_Rearrangement_Classification.md](../../../algorithms/Oncology/Complex_Rearrangement_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SV-001-Evidence.md](../../../Evidence/ONCO-SV-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SV-001.md](../../../../tests/TestSpecs/ONCO-SV-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `input` | object | Yes | — | The segment copy numbers in genome order and the number of structural variants in the region. |

### `input` object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `segmentCopyNumbers` | integer[] | Yes | Total copy number per segment in genome order (>= 0). |
| `structuralVariantCount` | integer | Yes | Number of clustered structural variants in the region (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `type` | string | The rearrangement type name. |
| `confidence` | string | Cortes-Ciriano confidence tier of the longest two-state run. |
| `oscillationCount` | integer | Copy-number state transitions between adjacent segments. |
| `oscillatingSegmentCount` | integer | Length of the longest run of segments alternating between two states. |
| `distinctStateCount` | integer | Number of distinct copy-number states in the profile. |
| `structuralVariantCount` | integer | The structural-variant burden, echoed. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `input` or its `segmentCopyNumbers` list is null. |
| 1001 | A copy number is negative, or `structuralVariantCount` is negative. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Eleven segments alternating 2/1 with 12 SVs

**User Prompt:**
> Is this region chromothriptic?

**Expected Tool Call:**

```json
{
  "tool": "classify_complex_rearrangement",
  "arguments": {
    "input": {
      "segmentCopyNumbers": [
        2,
        1,
        2,
        1,
        2,
        1,
        2,
        1,
        2,
        1,
        2
      ],
      "structuralVariantCount": 12
    }
  }
}
```

**Response:**

```json
{
  "type": "Chromothripsis",
  "confidence": "High",
  "oscillationCount": 10,
  "oscillatingSegmentCount": 11,
  "distinctStateCount": 2,
  "structuralVariantCount": 12
}
```

Ten transitions over exactly two states, an alternating run of all 11 segments (at least 7 -> `High`) and 12 clustered SVs (at least 6) satisfy every condition (TestSpec MCP-ONCO-001 D041; Magrangeas et al. 2011 / Korbel & Campbell 2013 / Cortes-Ciriano et al. 2020).

## Performance

- **Time Complexity:** O(segments)
- **Space Complexity:** O(distinct states)

## References

- Magrangeas, F. et al. (2011). Chromothripsis identifies a rare and aggressive entity among newly diagnosed multiple myeloma patients. *Blood* 118(3):675-678.
- Korbel, J. O. and Campbell, P. J. (2013). Criteria for inference of chromothripsis in cancer genomes. *Cell* 152(6):1226-1236.
- Cortes-Ciriano, I. et al. (2020). Comprehensive analysis of chromothripsis in 2,658 human cancers using whole-genome sequencing. *Nature Genetics* 52(3):331-341.

## See Also

[count_copy_number_state_oscillations](count_copy_number_state_oscillations.md), [test_breakpoint_clustering](test_breakpoint_clustering.md)
