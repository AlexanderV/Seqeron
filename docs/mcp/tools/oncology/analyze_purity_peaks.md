# analyze_purity_peaks

CNAqc analyze_peaks: QC a purity against the VAF peaks of simple karyotypes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `analyze_purity_peaks` |
| **Title** | Oncology — Analyze Purity Peaks |
| **Method ID** | `OncologyAnalyzer.AnalyzePurityPeaks` |
| **Binding** | `OncologyTools.AnalyzePurityPeaks` |
| **Backing unit** | ONCO-PURITY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

CNAqc's purity QC: a purity is only as good as the VAF peaks it predicts. For each analysed karyotype the expected peak of every multiplicity is computed, a kernel density of that karyotype's VAFs is peaked, and a data peak inside the band `delta_m` counts as matched. The per-karyotype scores combine into one score and a pass flag, which is `null` when no karyotype carried enough mutations to be analysed (Evidence INV-7). The gates — minimum karyotype size and absolute mutation count, purity error, VAF tolerance, kernel adjustment, matching strategy — are CNAqc's own. TestSpec 5.5 sources, at purity 0.7, the 1:1 peak 0.35 with band 0.025 and the 2:1 m = 1 peak 0.25925925925925924 with band 0.013717421124828532.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.AnalyzePurityPeaks`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.AnalyzePurityPeaks`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S005 / D005)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutations` | object[] | Yes | Mutations with their karyotype; VAF in [0, 1] and major >= minor >= 0. |
| `purity` | number | Yes | The tumour purity under QC, in (0, 1]. |
| `options` | object | No | Optional CNAqc options: karyotypes, minimum karyotype size and count, purity error, VAF tolerance, kernel adjustment, matching strategy and mixture peaks. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `purity` | number | The purity that was QC'd. |
| `score` | number | CNAqc's overall score of the purity. |
| `pass` | boolean \| null | Whether the purity passes CNAqc's QC; null when no karyotype was analysed. |
| `karyotypes` | object[] | One analysis per analysed karyotype. |
| `matches` | object[] | Every expected peak with its match, across the karyotypes. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mutation list or null entry; a VAF outside [0, 1] or not finite; a negative copy number or a minor above the major; a purity outside (0, 1] or not finite; an option out of range (a fraction outside its interval, a non-positive kernel adjustment, a bootstrap count below 1); an unknown matching-strategy name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The 1:1 peak at purity 0.7 (TestSpec 5.5, abridged)

**User Prompt:**
> Does a purity of 0.7 agree with the VAF peaks of these mutations?

**Expected Tool Call:**

```json
{
  "tool": "analyze_purity_peaks",
  "arguments": {
    "mutations": [
      {
        "vaf": 0.35,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "vaf": 0.34,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "vaf": 0.36,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      }
    ],
    "purity": 0.7,
    "options": {
      "minAbsoluteKaryotypeMutations": 1
    }
  }
}
```

**Response:**

```json
{
  "purity": 0.7,
  "matches": [
    {
      "majorCopyNumber": 1,
      "minorCopyNumber": 1,
      "multiplicity": 1,
      "expectedPeak": 0.35,
      "deltaVaf": 0.025,
      "matched": true
    }
  ]
}
```

Abridged: the expected peak 0.35 and the band 0.025 of the 1:1 karyotype at purity 0.7 are the sourced values of TestSpec 5.5 (the 2:1 m = 1 peak is 0.25925925925925924 with band 0.013717421124828532); a real response also carries `score`, `pass`, the per-karyotype densities and the matched data peak of each row. Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview, not on this page.

## Performance

- **Time Complexity:** O(mutations + grid) per karyotype
- **Space Complexity:** O(mutations + grid)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing. *Genome Biology* 25(1):38 (CNAqc).
- CNAqc 1.1.5 `R/equations.R` / `R/peak_algorithms.R` (Antonello et al. 2024).

## See Also

- [analyze_complex_karyotype_peaks](analyze_complex_karyotype_peaks.md), [analyze_subclonal_purity_peaks](analyze_subclonal_purity_peaks.md), [estimate_purity](estimate_purity.md), [fit_binomial_mixture](fit_binomial_mixture.md)
