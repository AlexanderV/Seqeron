# analyze_subclonal_purity_peaks

CNAqc analyze_peaks_subclonal: rank evolutionary models of a mixed segment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `analyze_subclonal_purity_peaks` |
| **Title** | Oncology — Analyze Sub-clonal Purity Peaks |
| **Method ID** | `OncologyAnalyzer.AnalyzeSubclonalPurityPeaks` |
| **Binding** | `OncologyTools.AnalyzeSubclonalPurityPeaks` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

For a segment whose copy number is itself sub-clonal — two karyotypes at a cancer cell fraction — CNAqc enumerates the evolutionary models that could produce it: the linear orderings, in which one karyotype descends from the other, and the branching one, in which both descend from the ancestral state. Each model predicts its own VAF peaks; the models are ranked by the proportion of their peaks that the segment's VAF density matches, and the best-scoring ones come back in `bestModels`. TestSpec 5.5 sources the unit's chr1 segment to the peaks {0.11570247933884296, 0.17355371900826447, 0.28925619834710742, 0.46280991735537186}.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.AnalyzeSubclonalPurityPeaks`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.AnalyzeSubclonalPurityPeaks`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S006 / D006)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Sub-clonal segments: two simple clonal karyotypes, the first subclone's CCF in (0, 1) and the mutation VAFs in [0, 1]. |
| `purity` | number | Yes | The tumour purity under QC, in (0, 1]. |
| `options` | object | No | Optional CNAqc options: minimum mutations, epsilon, kernel adjustment and the ancestral starting state. |

## Output Schema

The tool returns a JSON **array**: one analysis per analysed segment. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `segment` | object | The analysed segment. |
| `density` | object | The VAF kernel-density estimate of the segment. |
| `peaks` | object[] | The peaks of that density. |
| `expectedPeaks` | object[] | The expected peaks of every candidate model. |
| `rankings` | object[] | The candidate models with their matched proportion. |
| `bestModels` | object[] | The best-scoring models. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; an empty chromosome label; a segment whose end is before its start; a karyotype that is not one of CNAqc's simple clonal ones; a CCF outside (0, 1); a VAF outside [0, 1] or not finite; a purity outside (0, 1] or not finite; an option out of range. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A segment with two sub-clonal karyotypes (TestSpec 5.5, abridged)

**User Prompt:**
> Which evolutionary model explains this sub-clonal segment?

**Expected Tool Call:**

```json
{
  "tool": "analyze_subclonal_purity_peaks",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 1000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1,
        "secondMajorCopyNumber": 2,
        "secondMinorCopyNumber": 1,
        "ccf": 0.6,
        "vafs": [0.11570247933884296, 0.17355371900826447, 0.2892561983471074, 0.46280991735537186]
      }
    ],
    "purity": 0.7,
    "options": {
      "minMutations": 1
    }
  }
}
```

**Response:**

```json
[
  {
    "expectedPeaks": [
      {
        "modelId": "A1B1 -> A1A2B1 | A1B1",
        "model": "Branching",
        "expectedPeak": 0.11570247933884296,
        "matched": true
      }
    ]
  }
]
```

Abridged: the four peaks of the sourced chr1 row of TestSpec 5.5 are the VAFs above and the first of them is shown as an expected peak; a real response carries the echoed `segment`, the `density`, its `peaks`, every model's expected peaks with their genotypes and the `rankings` / `bestModels` lists. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(models x peaks + mutations + grid) per segment
- **Space Complexity:** O(mutations + grid)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).
- CNAqc 1.1.5 `R/equations.R` / `R/peak_algorithms.R` (Antonello et al. 2024).

## See Also

- [analyze_purity_peaks](analyze_purity_peaks.md), [analyze_complex_karyotype_peaks](analyze_complex_karyotype_peaks.md), [fit_subclonal_copy_number](fit_subclonal_copy_number.md)
