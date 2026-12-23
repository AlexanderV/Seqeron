# fit_signatures

Fit known signatures to an observed catalogue by non-negative least squares.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `fit_signatures` |
| **Title** | Oncology — Fit Signatures |
| **Method ID** | `OncologyAnalyzer.FitSignatures` |
| **Binding** | `OncologyTools.FitSignatures` |
| **Backing unit** | ONCO-SIG-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Solves the non-negative least-squares problem `min ||catalog - S x||` over `x >= 0` (Lawson and Hanson 1974), the refitting step of deconstructSigs. The result carries the raw exposures, the exposures divided by their sum, the catalogue the exposures reproduce and the cosine similarity between observation and reconstruction; a similarity that is not finite reaches the model as `null` (Evidence INV-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.FitSignatures`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.FitSignatures`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S106 / D106)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `catalog` | number[] | Yes | The observed catalogue: one finite non-negative count per channel, e.g. 96 channels. |
| `signatures` | number[][] | Yes | The signatures to fit, each with one finite non-negative weight per catalogue channel. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exposures` | number[] | Non-negative exposure of every signature. |
| `normalizedExposures` | number[] | The exposures divided by their sum. |
| `reconstruction` | number[] | The catalogue the fitted exposures reproduce. |
| `reconstructionCosineSimilarity` | number \| null | Cosine similarity between the observed and the reconstructed catalogue; null when not finite. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null catalogue, null signature matrix or null row; a negative or non-finite value; a signature whose length differs from the catalogue. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Single signature that reproduces the catalogue exactly

**User Prompt:**
> Fit this one signature to the observed catalogue.

**Expected Tool Call:**

```json
{
  "tool": "fit_signatures",
  "arguments": {
    "catalog": [10.0],
    "signatures": [
      [1.0]
    ]
  }
}
```

**Response:**

```json
{
  "exposures": [10.0],
  "normalizedExposures": [1.0],
  "reconstruction": [10.0],
  "reconstructionCosineSimilarity": 1.0
}
```

The one-channel, one-signature case the TestSpec also uses for `bootstrap_signature_exposures` (D016): the NNLS solution is the count itself and the reconstruction is exact.

## Performance

- **Time Complexity:** O(iterations x channels x signatures) (active-set NNLS)
- **Space Complexity:** O(channels x signatures)

## References

- Lawson, C. L. and Hanson, R. J. (1974). *Solving Least Squares Problems* (non-negative least squares).
- Rosenthal, R. et al. (2016). deconstructSigs. *Genome Biology* 17:31.
- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).

## See Also

- [reconstruct_signature_catalog](reconstruct_signature_catalog.md), [bootstrap_signature_exposures](bootstrap_signature_exposures.md), [classify_mutational_process](classify_mutational_process.md)
