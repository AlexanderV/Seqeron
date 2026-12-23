# bootstrap_signature_exposures

Percentile confidence intervals of signature exposures.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `bootstrap_signature_exposures` |
| **Title** | Oncology — Bootstrap Signature Exposures |
| **Method ID** | `OncologyAnalyzer.BootstrapExposures` |
| **Binding** | `OncologyTools.BootstrapSignatureExposures` |
| **Backing unit** | ONCO-SIG-003 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Resamples the observed catalogue, refits the signatures in every replicate and reports the percentile bounds of each exposure beside the point estimate fitted on the observation itself (which equals `fit_signatures`, TestSpec D106). The `seed` is required, because the resampling is random and the library default would be the wall clock (Evidence D-5 / ASM-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.BootstrapSignatureExposures`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.BootstrapExposures`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S016 / D016)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `catalog` | integer[] | Yes | The observed catalogue: one non-negative mutation count per channel. |
| `signatures` | number[][] | Yes | The signatures to fit, each with one finite non-negative weight per catalogue channel. |
| `seed` | integer | Yes | Seed of the resampling; the same arguments always give the same intervals. |
| `replicates` | integer | No | Bootstrap replicates (>= 1); library default 1000. |
| `confidence` | number | No | Two-sided confidence level in (0, 1), exclusive; library default 0.95. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `intervals` | object[] | One interval per signature, in signature order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null catalogue, null signature matrix or null row; a negative count; a signature whose length differs from the catalogue; replicates below 1; confidence outside the open interval (0, 1). |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Degenerate one-channel catalogue (TestSpec D016)

**User Prompt:**
> Bootstrap the exposure of this single signature.

**Expected Tool Call:**

```json
{
  "tool": "bootstrap_signature_exposures",
  "arguments": {
    "catalog": [10],
    "signatures": [
      [1.0]
    ],
    "seed": 42,
    "replicates": 100
  }
}
```

**Response:**

```json
{
  "intervals": [
    {
      "pointEstimate": 10.0,
      "mean": 10.0,
      "lower": 10.0,
      "upper": 10.0,
      "confidence": 0.95
    }
  ]
}
```

With one channel and one signature every resample reproduces the same fit, so point estimate, mean and both bounds are 10 (TestSpec D016, ONCO-SIG-003 M1).

## Performance

- **Time Complexity:** O(replicates x NNLS)
- **Space Complexity:** O(replicates x signatures)

## References

- Huang, X. et al. (2018). Detecting presence of mutational signatures in cancer with confidence. *Bioinformatics* 34(2):330-337 (sigminer `sig_fit_bootstrap`).
- Lawson, C. L. and Hanson, R. J. (1974). *Solving Least Squares Problems* (non-negative least squares).

## See Also

- [fit_signatures](fit_signatures.md), [classify_mutational_process](classify_mutational_process.md)
