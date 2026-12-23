# detect_hrd_from_components

HRD determination from three already-computed scar counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_hrd_from_components` |
| **Tool Title** | Oncology — Detect HRD from Components |
| **Method ID** | `OncologyAnalyzer.DetectHRD` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectHrdFromComponents` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The **components** overload of `DetectHRD`: all three counts are supplied, nothing is derived. It is the one-call form of [`hrd_score`](hrd_score.md) followed by [`classify_hrd_status`](classify_hrd_status.md), and it echoes the components back so that a reported score always carries the three numbers behind it.

Use [`detect_hrd`](detect_hrd.md) instead when the HRD-LOH count should be derived from allele-specific segments rather than supplied.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.DetectHRD`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.DetectHrdFromComponents`)
- Algorithm doc: [HRD_Score.md](../../../algorithms/Oncology/HRD_Score.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HRD-001-Evidence.md](../../../Evidence/ONCO-HRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HRD-001.md](../../../../tests/TestSpecs/ONCO-HRD-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `components` | object | Yes | — | The HRD-LOH, telomeric-allelic-imbalance and large-scale-state-transition counts, each >= 0. |

### `components` - the three scar counts (`HrdComponentsItem`)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `loh` | integer | Yes | HRD-LOH count (>= 0), Abkevich et al. 2012. |
| `tai` | integer | Yes | Telomeric allelic-imbalance count (>= 0), Birkbak et al. 2012. |
| `lst` | integer | Yes | Large-scale state-transition count (>= 0), Popova et al. 2012. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `components` | object | The three scar components, as supplied. |
| `score` | integer | Unweighted sum `loh + tai + lst`. |
| `status` | string | HRD status name: `HrdNegative` or `HrdHigh`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `components` is null (`ArgumentNullException`). |
| 1001 | A component count is negative (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Components (5, 4, 3) -> 12, HRD-negative

**User Prompt:**
> HRD verdict for LOH 5, TAI 4, LST 3?

**Expected Tool Call:**

```json
{
  "tool": "detect_hrd_from_components",
  "arguments": {
    "components": {
      "loh": 5,
      "tai": 4,
      "lst": 3
    }
  }
}
```

**Response:**

```json
{
  "components": {
    "loh": 5,
    "tai": 4,
    "lst": 3
  },
  "score": 12,
  "status": "HrdNegative"
}
```

5 + 4 + 3 = 12, below 42 (ONCO-HRD-001 M2; TestSpec MCP-ONCO-001 D072).

### Example 2: Components (20, 15, 12) -> 47, HRD-high

**User Prompt:**
> HRD verdict for LOH 20, TAI 15, LST 12?

**Expected Tool Call:**

```json
{
  "tool": "detect_hrd_from_components",
  "arguments": {
    "components": {
      "loh": 20,
      "tai": 15,
      "lst": 12
    }
  }
}
```

**Response:**

```json
{
  "components": {
    "loh": 20,
    "tai": 15,
    "lst": 12
  },
  "score": 47,
  "status": "HrdHigh"
}
```

20 + 15 + 12 = 47, at or above 42 (ONCO-HRD-001 M8, end-to-end high).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Telli, M. L. et al. (2016). Homologous Recombination Deficiency (HRD) Score Predicts Response to Platinum-Containing Neoadjuvant Chemotherapy in Patients with Triple-Negative Breast Cancer. *Clinical Cancer Research* 22(15):3764-3773.
- Abkevich, V. et al. (2012). Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. *British Journal of Cancer* 107(10):1776-1782.
- Birkbak, N. J. et al. (2012). Telomeric allelic imbalance indicates defective DNA repair and sensitivity to DNA-damaging agents. *Cancer Discovery* 2(4):366-375.
- Popova, T. et al. (2012). Ploidy and large-scale genomic instability consistently identify basal-like breast carcinomas with BRCA1/2 inactivation. *Cancer Research* 72(21):5454-5462.

## See Also

[detect_hrd](detect_hrd.md), [hrd_score](hrd_score.md), [classify_hrd_status](classify_hrd_status.md)
