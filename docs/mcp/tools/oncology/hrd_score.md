# hrd_score

Combined homologous-recombination-deficiency score from the three scar counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `hrd_score` |
| **Tool Title** | Oncology — HRD Score |
| **Method ID** | `OncologyAnalyzer.CalculateHRDScore` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.HrdScore` |
| **Backing Unit** | ONCO-HRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Adds the three genomic-scar counts of the myChoice HRD assay with **no weighting**: `score = loh + tai + lst` (Telli et al. 2016). The three components measure different scars of the same defect - segmental loss of heterozygosity (Abkevich et al. 2012), telomeric allelic imbalance (Birkbak et al. 2012) and large-scale state transitions (Popova et al. 2012) - and the sum is symmetric in them.

Each count must be non-negative; the tool rejects a negative count before delegating. Classify the sum with [`classify_hrd_status`](classify_hrd_status.md), or do both in one call with [`detect_hrd_from_components`](detect_hrd_from_components.md).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.CalculateHRDScore`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.HrdScore`)
- Algorithm doc: [HRD_Score.md](../../../algorithms/Oncology/HRD_Score.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HRD-001-Evidence.md](../../../Evidence/ONCO-HRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HRD-001.md](../../../../tests/TestSpecs/ONCO-HRD-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `loh` | integer | Yes | — | HRD-LOH count (>= 0), Abkevich et al. 2012. |
| `tai` | integer | Yes | — | Telomeric allelic-imbalance count (>= 0), Birkbak et al. 2012. |
| `lst` | integer | Yes | — | Large-scale state-transition count (>= 0), Popova et al. 2012. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | integer | Unweighted sum `loh + tai + lst`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A component count cannot be negative (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Telli 2016 worked triple (20, 15, 12)

**User Prompt:**
> What is the HRD score for LOH 20, TAI 15 and LST 12?

**Expected Tool Call:**

```json
{
  "tool": "hrd_score",
  "arguments": {
    "loh": 20,
    "tai": 15,
    "lst": 12
  }
}
```

**Response:**

```json
{
  "score": 47
}
```

20 + 15 + 12 = 47 (ONCO-HRD-001 Evidence, "worked boundary examples"; TestSpec MCP-ONCO-001 D121).

### Example 2: Near-diploid sample

**User Prompt:**
> HRD score of a sample with no scars at all?

**Expected Tool Call:**

```json
{
  "tool": "hrd_score",
  "arguments": {
    "loh": 0,
    "tai": 0,
    "lst": 0
  }
}
```

**Response:**

```json
{
  "score": 0
}
```

No scar of any kind -> score 0 (ONCO-HRD-001 Evidence, near-diploid row).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Telli, M. L. et al. (2016). Homologous Recombination Deficiency (HRD) Score Predicts Response to Platinum-Containing Neoadjuvant Chemotherapy in Patients with Triple-Negative Breast Cancer. *Clinical Cancer Research* 22(15):3764-3773.
- Abkevich, V. et al. (2012). Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. *British Journal of Cancer* 107(10):1776-1782.
- Birkbak, N. J. et al. (2012). Telomeric allelic imbalance indicates defective DNA repair and sensitivity to DNA-damaging agents. *Cancer Discovery* 2(4):366-375.
- Popova, T. et al. (2012). Ploidy and large-scale genomic instability consistently identify basal-like breast carcinomas with BRCA1/2 inactivation. *Cancer Research* 72(21):5454-5462.

## See Also

[classify_hrd_status](classify_hrd_status.md), [detect_hrd](detect_hrd.md), [detect_hrd_from_components](detect_hrd_from_components.md), [hrd_loh_score](hrd_loh_score.md)
