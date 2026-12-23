# select_signature_rank

Choose how many signatures a count matrix supports (stability versus error).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `select_signature_rank` |
| **Title** | Oncology — Select Signature Rank |
| **Method ID** | `OncologyAnalyzer.SelectRank` |
| **Binding** | `OncologyTools.SelectSignatureRank` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Runs `extract_signatures` several times per candidate rank, clusters the runs and picks the rank from the silhouette stability and the reconstruction error, the selection block of SigProfilerExtractor. Above rank 1 more than one run is needed, because stability comes from clustering the runs. Every candidate rank is reported with its diagnostics, so the choice can be audited; a diagnostic that is not finite reaches the model as `null` (Evidence INV-7). The `seed` is required, because the run series is random (Evidence D-5 / ASM-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.SelectSignatureRank`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.SelectRank`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S176 / D176)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `countMatrix` | number[][] | Yes | The count matrix: one row per mutation channel, one column per sample; rectangular, with finite non-negative counts. |
| `minRank` | integer | Yes | Smallest candidate rank (>= 1). |
| `maxRank` | integer | Yes | Largest candidate rank (>= minRank and at most the number of channels). |
| `seed` | integer | Yes | Seed of the run series; the same arguments always give the same selection. |
| `runs` | integer | No | Independent factorisations per rank (>= 1); above rank 1 more than one run is needed, since stability comes from clustering the runs. Library default 20. |
| `objective` | string \| null | No | NMF objective, case-insensitive: KullbackLeibler (library default) or Frobenius. |
| `stabilityThreshold` | number | No | Average silhouette stability a rank must reach, in [0, 1]; library default 0.80. |
| `minStability` | number | No | Smallest per-signature stability a rank must reach, in [0, 1]; library default 0.20. |
| `maxIterations` | integer | No | Maximum multiplicative updates per run (>= 1); library default 10000. |
| `tolerance` | number | No | Relative objective change at which a run stops (>= 0); library default 1e-10. |
| `resample` | boolean | No | true (library default): each run resamples the count matrix, as SigProfilerExtractor does; false: every run sees the observed matrix. |
| `combinedStability` | number | No | Combined-stability threshold of the selection block, a fraction in [0, 1]; library default 1.0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `selectedRank` | integer | The rank the selection block picks. |
| `perRank` | object[] | Diagnostics of every evaluated rank, in ascending rank order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null matrix or null row; a ragged matrix; a negative or non-finite count; minRank below 1; maxRank below minRank or above the number of channels; runs below 1; a stability threshold outside [0, 1]; maxIterations below 1; negative tolerance; unknown objective name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Three-signature cohort (TestSpec 5.5: rank 3) — shape

**User Prompt:**
> How many mutational signatures does this cohort support?

**Expected Tool Call:**

```json
{
  "tool": "select_signature_rank",
  "arguments": {
    "countMatrix": [
      [10.0, 0.0, 5.0],
      [0.0, 10.0, 5.0],
      [5.0, 5.0, 10.0]
    ],
    "minRank": 1,
    "maxRank": 3,
    "seed": 42,
    "runs": 5
  }
}
```

**Response:**

```json
{
  "selectedRank": 3,
  "perRank": [
    {
      "rank": 3,
      "copheneticCorrelation": 1.0,
      "averageStability": 1.0,
      "minimumStability": 1.0,
      "meanReconstructionError": 0.0,
      "medianSampleRelativeL2Error": 0.0,
      "rankSumPValue": null
    }
  ]
}
```

Illustrative shape only: the numeric values depend on the data, and the sourced oracle for this tool is pinned in the TestSpec row named in the Overview. TestSpec 5.5 sources `rank 3` against SigProfilerExtractor 1.6.1 `subroutines.py`; the `perRank` row here is shown abridged (one of the three evaluated ranks) to document the field layout.

## Performance

- **Time Complexity:** O(ranks x runs x NMF)
- **Space Complexity:** O(runs x channels x rank)

## References

- Islam, S. M. A. et al. (2022). Uncovering novel mutational signatures by de novo extraction with SigProfilerExtractor. *Cell Genomics* 2(11):100179.
- Brunet, J.-P. et al. (2004). Metagenes and molecular pattern discovery using matrix factorization. *PNAS* 101(12):4164-4169.
- Lee, D. D. and Seung, H. S. (2001). Algorithms for non-negative matrix factorization. *NIPS* 13:556-562.

## See Also

- [extract_signatures](extract_signatures.md), [match_to_reference_signatures](match_to_reference_signatures.md)
