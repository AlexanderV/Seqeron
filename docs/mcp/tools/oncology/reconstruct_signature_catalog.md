# reconstruct_signature_catalog

Rebuild a mutation catalogue from signatures and exposures.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `reconstruct_signature_catalog` |
| **Title** | Oncology — Reconstruct Signature Catalog |
| **Method ID** | `OncologyAnalyzer.ReconstructCatalog` |
| **Binding** | `OncologyTools.ReconstructSignatureCatalog` |
| **Backing unit** | ONCO-SIG-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The matrix product signatures times exposures: channel `c` of the reconstructed catalogue is the sum over signatures of `signature[s][c] * exposure[s]`. All signatures must span the same channels and there must be one exposure per signature. TestSpec 5.5 sources the reconstruction against MutationalPatterns (Blokzijl et al. 2018).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.ReconstructSignatureCatalog`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.ReconstructCatalog`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S168 / D168)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `signatures` | number[][] | Yes | The signatures, each with one finite non-negative weight per channel; all signatures span the same channels. |
| `exposures` | number[] | Yes | One finite exposure per signature, in signature order; normally non-negative. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `catalog` | number[] | The reconstructed per-channel counts, signatures times exposures. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null matrix, null row or null exposure vector; ragged signature matrix; a value that is not finite; a different number of exposures than signatures. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two flat signatures at exposure 5 each (TestSpec 5.5: 5.0 per channel)

**User Prompt:**
> Reconstruct the catalogue from these two signatures and exposures.

**Expected Tool Call:**

```json
{
  "tool": "reconstruct_signature_catalog",
  "arguments": {
    "signatures": [
      [0.5, 0.5],
      [0.5, 0.5]
    ],
    "exposures": [5.0, 5.0]
  }
}
```

**Response:**

```json
{
  "catalog": [5.0, 5.0]
}
```

0.5*5 + 0.5*5 = 5.0 in each of the two channels, the per-channel value TestSpec 5.5 sources from MutationalPatterns.

## Performance

- **Time Complexity:** O(signatures x channels)
- **Space Complexity:** O(channels)

## References

- Blokzijl, F. et al. (2018). MutationalPatterns. *Genome Medicine* 10:33.
- Rosenthal, R. et al. (2016). deconstructSigs. *Genome Biology* 17:31.

## See Also

- [fit_signatures](fit_signatures.md), [signature_cosine_similarity](signature_cosine_similarity.md)
