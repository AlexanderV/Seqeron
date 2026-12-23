# count_hla_unique_reads

Count the reads supporting each mismatch position of an HLA allele, each read only once.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `count_hla_unique_reads` |
| **Tool Title** | Oncology — Count HLA Unique Reads |
| **Method ID** | `OncologyAnalyzer.CountHlaUniqueReads` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CountHlaUniqueReads` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

LOHHLA step 4. Each read span is assigned to the **first** mismatch position it covers, so a read spanning several sites contributes to exactly one of them and the counts never double-count coverage. Positions covered by no read are reported with a count of **0** rather than omitted, so the output always has one entry per distinct mismatch position.

Repeated positions in `mismatchPositions` are ignored; the keys of `counts` are the distinct positions.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.CountHlaUniqueReads`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.CountHlaUniqueReads`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `reads` | object[] | Yes | — | The read spans: a read name and its 1-based first and last covered position. |
| `mismatchPositions` | integer[] | Yes | — | The 1-based mismatch positions of the allele; repetitions are ignored. |

### `reads[]` item

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `name` | string | Yes | Read name. |
| `start` | integer | Yes | 1-based first covered position. |
| `end` | integer | Yes | 1-based last covered position; must not be before `start`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `counts` | object | Reads assigned to each distinct mismatch position, keyed by the position (as a JSON object key); a position with no read has a count of 0. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `reads`, a read, or `mismatchPositions` is null. |
| 1001 | A read name is empty or whitespace, or a span or position is not a valid 1-based coordinate. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A read spanning both sites is counted once

**User Prompt:**
> How many reads support each mismatch position?

**Expected Tool Call:**

```json
{
  "tool": "count_hla_unique_reads",
  "arguments": {
    "reads": [
      {
        "name": "r1",
        "start": 1,
        "end": 5
      },
      {
        "name": "r2",
        "start": 4,
        "end": 9
      },
      {
        "name": "r3",
        "start": 1,
        "end": 10
      }
    ],
    "mismatchPositions": [
      3,
      7
    ]
  }
}
```

**Response:**

```json
{
  "counts": {
    "3": 2,
    "7": 1
  }
}
```

`r1` covers only position 3, `r2` only position 7, and `r3` covers both - so `r3` is counted at the **first** position it covers (3) and nowhere else. A position covered by no read would appear with a count of 0 (MCP-ONCO-001 Evidence, LOHHLA step 4 rows; `bedtools intersect -loj` followed by the first row per read name).

## Performance

- **Time Complexity:** O(reads x distinct positions)
- **Space Complexity:** O(distinct positions)

## References

- McGranahan, N. et al. (2017). Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. *Cell* 171(6):1259-1271 (LOHHLA).

## See Also

[find_hla_mismatch_sites](find_hla_mismatch_sites.md), [estimate_hla_allele_loss](estimate_hla_allele_loss.md)
