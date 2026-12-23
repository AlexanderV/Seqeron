# extract_signatures

Extract mutational signatures de novo by non-negative matrix factorisation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `extract_signatures` |
| **Title** | Oncology — Extract Signatures (NMF) |
| **Method ID** | `OncologyAnalyzer.ExtractSignatures` |
| **Binding** | `OncologyTools.ExtractSignatures` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Factorises the channels-by-samples count matrix into `signatures x exposures` with the multiplicative updates of Lee and Seung 2001, under either the Frobenius or the Kullback-Leibler objective. Each signature is L1-normalised and the scale moves into the exposures, as Alexandrov et al. 2013 report them. The run stops when the relative objective change falls to `tolerance` or after `maxIterations` updates; `tolerance = 0` uses every iteration. The `seed` is required, because the initial factors are random and a wall-clock default would make the tool non-reproducible (Evidence D-5 / ASM-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.ExtractSignatures`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.ExtractSignatures`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S098 / D098)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `countMatrix` | number[][] | Yes | The count matrix: one row per mutation channel, one column per sample; rectangular, with finite non-negative counts. |
| `rank` | integer | Yes | Number of signatures to extract (>= 1 and at most the number of channels). |
| `seed` | integer | Yes | Seed of the initial factors; the same arguments always give the same factorisation. |
| `maxIterations` | integer | No | Maximum multiplicative updates (>= 1); library default 10000. |
| `tolerance` | number | No | Relative objective change at which the run stops (>= 0); library default 1e-10, and 0 uses every iteration. |
| `objective` | string \| null | No | NMF objective, case-insensitive: Frobenius (default, squared error) or KullbackLeibler (the divergence of the count model). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `signatures` | array[] | The extracted signatures (channels x rank), L1-normalised per signature. |
| `exposures` | array[] | The per-sample exposures (rank x samples). |
| `finalResidual` | number | Value of the objective after the last update. |
| `iterations` | integer | Number of multiplicative updates performed. |
| `objectiveHistory` | number[] | The objective after each recorded update. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null matrix or null row; a ragged matrix; a negative or non-finite count; rank below 1 or above the number of channels; maxIterations below 1; negative tolerance; unknown objective name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Rank-1 factorisation, every iteration used (TestSpec 5.5: 200 iterations)

**User Prompt:**
> Extract one signature from this two-channel, two-sample matrix.

**Expected Tool Call:**

```json
{
  "tool": "extract_signatures",
  "arguments": {
    "countMatrix": [
      [2.0, 4.0],
      [1.0, 2.0]
    ],
    "rank": 1,
    "seed": 42,
    "maxIterations": 200,
    "tolerance": 0.0
  }
}
```

**Response:**

```json
{
  "iterations": 200
}
```

Abridged: only the field TestSpec 5.5 sources is shown (200 updates, because `tolerance = 0` disables early stopping). The full payload also carries `signatures`, `exposures`, `finalResidual` and `objectiveHistory`; their numeric oracle is the ONCO-SIG-001 dataset, not this page.

## Performance

- **Time Complexity:** O(iterations x channels x samples x rank)
- **Space Complexity:** O(channels x rank + rank x samples)

## References

- Lee, D. D. and Seung, H. S. (2001). Algorithms for non-negative matrix factorization. *NIPS* 13:556-562.
- Alexandrov, L. B. et al. (2013). Deciphering signatures of mutational processes operative in human cancer. *Cell Reports* 3(1):246-259.

## See Also

- [select_signature_rank](select_signature_rank.md), [match_to_reference_signatures](match_to_reference_signatures.md), [fit_signatures](fit_signatures.md)
