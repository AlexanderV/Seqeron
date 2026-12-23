# build_sbs96_catalog

Tally substitutions into the 96-channel COSMIC SBS catalogue.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `build_sbs96_catalog` |
| **Title** | Oncology — Build SBS96 Catalog |
| **Method ID** | `OncologyAnalyzer.Build96ContextCatalog` |
| **Binding** | `OncologyTools.BuildSbs96Catalog` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Classifies every variant with `classify_sbs_context` and tallies it into its channel. All 96 channels are present in the result, so the spectrum has a fixed shape, and the counts sum to the number of input variants: the catalogue is a partition of the input. TestSpec D019 pins two mutations that fold into the same pyrimidine-strand channel and a 96-length result.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.BuildSbs96Catalog`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.Build96ContextCatalog`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S019 / D019)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | object[] | Yes | The substitutions, each with its 5' base, reference base, alternate base and 3' base. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `catalog` | object (channel to count) | All 96 channels with their counts; unpopulated channels are present with 0. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null variant list or null entry; a base that is not a single A, C, G or T; an alternate base equal to the reference base. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two mutations folding into one channel (TestSpec D019)

**User Prompt:**
> Build the SBS96 catalogue from these two substitutions.

**Expected Tool Call:**

```json
{
  "tool": "build_sbs96_catalog",
  "arguments": {
    "variants": [
      {
        "fivePrime": "A",
        "referenceAllele": "C",
        "alternateAllele": "A",
        "threePrime": "A"
      },
      {
        "fivePrime": "T",
        "referenceAllele": "G",
        "alternateAllele": "T",
        "threePrime": "T"
      }
    ]
  }
}
```

**Response:**

```json
{
  "catalog": {
    "A[C>A]A": 2,
    "A[C>A]C": 0,
    "A[C>A]G": 0,
    "A[C>A]T": 0,
    "C[C>A]A": 0,
    "C[C>A]C": 0,
    "C[C>A]G": 0,
    "C[C>A]T": 0,
    "G[C>A]A": 0,
    "G[C>A]C": 0,
    "G[C>A]G": 0,
    "G[C>A]T": 0,
    "T[C>A]A": 0,
    "T[C>A]C": 0,
    "T[C>A]G": 0,
    "T[C>A]T": 0,
    "A[C>G]A": 0,
    "A[C>G]C": 0,
    "A[C>G]G": 0,
    "A[C>G]T": 0,
    "C[C>G]A": 0,
    "C[C>G]C": 0,
    "C[C>G]G": 0,
    "C[C>G]T": 0,
    "G[C>G]A": 0,
    "G[C>G]C": 0,
    "G[C>G]G": 0,
    "G[C>G]T": 0,
    "T[C>G]A": 0,
    "T[C>G]C": 0,
    "T[C>G]G": 0,
    "T[C>G]T": 0,
    "A[C>T]A": 0,
    "A[C>T]C": 0,
    "A[C>T]G": 0,
    "A[C>T]T": 0,
    "C[C>T]A": 0,
    "C[C>T]C": 0,
    "C[C>T]G": 0,
    "C[C>T]T": 0,
    "G[C>T]A": 0,
    "G[C>T]C": 0,
    "G[C>T]G": 0,
    "G[C>T]T": 0,
    "T[C>T]A": 0,
    "T[C>T]C": 0,
    "T[C>T]G": 0,
    "T[C>T]T": 0,
    "A[T>A]A": 0,
    "A[T>A]C": 0,
    "A[T>A]G": 0,
    "A[T>A]T": 0,
    "C[T>A]A": 0,
    "C[T>A]C": 0,
    "C[T>A]G": 0,
    "C[T>A]T": 0,
    "G[T>A]A": 0,
    "G[T>A]C": 0,
    "G[T>A]G": 0,
    "G[T>A]T": 0,
    "T[T>A]A": 0,
    "T[T>A]C": 0,
    "T[T>A]G": 0,
    "T[T>A]T": 0,
    "A[T>C]A": 0,
    "A[T>C]C": 0,
    "A[T>C]G": 0,
    "A[T>C]T": 0,
    "C[T>C]A": 0,
    "C[T>C]C": 0,
    "C[T>C]G": 0,
    "C[T>C]T": 0,
    "G[T>C]A": 0,
    "G[T>C]C": 0,
    "G[T>C]G": 0,
    "G[T>C]T": 0,
    "T[T>C]A": 0,
    "T[T>C]C": 0,
    "T[T>C]G": 0,
    "T[T>C]T": 0,
    "A[T>G]A": 0,
    "A[T>G]C": 0,
    "A[T>G]G": 0,
    "A[T>G]T": 0,
    "C[T>G]A": 0,
    "C[T>G]C": 0,
    "C[T>G]G": 0,
    "C[T>G]T": 0,
    "G[T>G]A": 0,
    "G[T>G]C": 0,
    "G[T>G]G": 0,
    "G[T>G]T": 0,
    "T[T>G]A": 0,
    "T[T>G]C": 0,
    "T[T>G]G": 0,
    "T[T>G]T": 0
  }
}
```

(T, G, T, T) reverse-complements to `A[C>A]A`, so both variants land in that channel; the other 95 channels are present with count 0.

## Performance

- **Time Complexity:** O(n) in the variants
- **Space Complexity:** O(96) constant

## References

- Alexandrov, L. B. et al. (2013). Deciphering signatures of mutational processes operative in human cancer. *Cell Reports* 3(1):246-259.
- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).

## See Also

- [classify_sbs_context](classify_sbs_context.md), [list_sbs96_channels](list_sbs96_channels.md), [fit_signatures](fit_signatures.md)
