# analyze_complex_karyotype_peaks

CNAqc analyze_peaks_general: the peak analysis of complex karyotypes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `analyze_complex_karyotype_peaks` |
| **Title** | Oncology — Analyze Complex Karyotype Peaks |
| **Method ID** | `OncologyAnalyzer.AnalyzeComplexKaryotypePeaks` |
| **Binding** | `OncologyTools.AnalyzeComplexKaryotypePeaks` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The general counterpart of [analyze_purity_peaks](analyze_purity_peaks.md): every karyotype that is not one of CNAqc's five simple clonal ones is analysed with expected peaks over every multiplicity from 1 up to the major copy number, and each karyotype reports how many of them a data peak matched. `ran` says whether any karyotype passed the mutation gates at all. TestSpec 5.5 sources the 3:1 karyotype at purity 0.6 to the expected peaks {0.1875, 0.375, 0.5625}.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.AnalyzeComplexKaryotypePeaks`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.AnalyzeComplexKaryotypePeaks`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S002 / D002)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutations` | object[] | Yes | Mutations with their karyotype; VAF in [0, 1] and major >= minor >= 0. |
| `purity` | number | Yes | The tumour purity under QC, in (0, 1]. |
| `options` | object | No | Optional CNAqc options: minimum karyotype size and count, purity error, VAF tolerance and kernel adjustment. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | The purity that was QC'd. |
| `ran` | boolean | Whether any karyotype passed the mutation gates. |
| `karyotypes` | object[] | One analysis per analysed complex karyotype. |
| `expectedPeaks` | object[] | Every expected peak, across the karyotypes. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mutation list or null entry; a VAF outside [0, 1] or not finite; a negative copy number or a minor above the major; a purity outside (0, 1] or not finite; an option out of range. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The 3:1 karyotype at purity 0.6 (TestSpec 5.5, abridged)

**User Prompt:**
> Check the peaks of my 3:1 segments at purity 0.6.

**Expected Tool Call:**

```json
{
  "tool": "analyze_complex_karyotype_peaks",
  "arguments": {
    "mutations": [
      {
        "vaf": 0.1875,
        "majorCopyNumber": 3,
        "minorCopyNumber": 1
      },
      {
        "vaf": 0.375,
        "majorCopyNumber": 3,
        "minorCopyNumber": 1
      },
      {
        "vaf": 0.5625,
        "majorCopyNumber": 3,
        "minorCopyNumber": 1
      }
    ],
    "purity": 0.6,
    "options": {
      "minAbsoluteKaryotypeMutations": 1
    }
  }
}
```

**Response:**

```json
{
  "purity": 0.6,
  "ran": true,
  "expectedPeaks": [
    {
      "majorCopyNumber": 3,
      "minorCopyNumber": 1,
      "multiplicity": 1,
      "expectedPeak": 0.1875
    },
    {
      "majorCopyNumber": 3,
      "minorCopyNumber": 1,
      "multiplicity": 2,
      "expectedPeak": 0.375
    },
    {
      "majorCopyNumber": 3,
      "minorCopyNumber": 1,
      "multiplicity": 3,
      "expectedPeak": 0.5625
    }
  ]
}
```

Abridged: the three expected peaks {0.1875, 0.375, 0.5625} of 3:1 at purity 0.6 are the sourced values of TestSpec 5.5 (4:1 runs from 0.15789473684210525 to 0.63157894736842102); a real response also carries each peak's `matched` flag and the per-karyotype densities and counts. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(mutations + grid) per karyotype
- **Space Complexity:** O(mutations + grid)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).
- CNAqc 1.1.5 `R/equations.R` / `R/peak_algorithms.R` (Antonello et al. 2024).

## See Also

- [analyze_purity_peaks](analyze_purity_peaks.md), [analyze_subclonal_purity_peaks](analyze_subclonal_purity_peaks.md)
