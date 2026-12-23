# list_sbs96_channels

The 96 COSMIC SBS96 channel names in their canonical order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `list_sbs96_channels` |
| **Title** | Oncology — List SBS96 Channels |
| **Method ID** | `OncologyAnalyzer.EnumerateSbs96Channels` |
| **Binding** | `OncologyTools.ListSbs96Channels` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns the fixed channel order the catalogue and the signature vectors of this server use: the six pyrimidine substitutions C>A, C>G, C>T, T>A, T>C, T>G, each with its sixteen contexts, the 5' base cycling A, C, G, T outside the 3' base. The order is the one `EnumerateSbs96Channels` builds, so a caller can align its own 96-element vectors with it.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.ListSbs96Channels`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.EnumerateSbs96Channels`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S145 / D145)

## Input Schema

No parameters.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `channels` | string[] | The 96 COSMIC SBS96 channel names, in their canonical order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The canonical 96 channels (TestSpec D145)

**User Prompt:**
> List the 96 SBS channels in COSMIC order.

**Expected Tool Call:**

```json
{
  "tool": "list_sbs96_channels",
  "arguments": {}
}
```

**Response:**

```json
{
  "channels": [
    "A[C>A]A",
    "A[C>A]C",
    "A[C>A]G",
    "A[C>A]T",
    "C[C>A]A",
    "C[C>A]C",
    "C[C>A]G",
    "C[C>A]T",
    "G[C>A]A",
    "G[C>A]C",
    "G[C>A]G",
    "G[C>A]T",
    "T[C>A]A",
    "T[C>A]C",
    "T[C>A]G",
    "T[C>A]T",
    "A[C>G]A",
    "A[C>G]C",
    "A[C>G]G",
    "A[C>G]T",
    "C[C>G]A",
    "C[C>G]C",
    "C[C>G]G",
    "C[C>G]T",
    "G[C>G]A",
    "G[C>G]C",
    "G[C>G]G",
    "G[C>G]T",
    "T[C>G]A",
    "T[C>G]C",
    "T[C>G]G",
    "T[C>G]T",
    "A[C>T]A",
    "A[C>T]C",
    "A[C>T]G",
    "A[C>T]T",
    "C[C>T]A",
    "C[C>T]C",
    "C[C>T]G",
    "C[C>T]T",
    "G[C>T]A",
    "G[C>T]C",
    "G[C>T]G",
    "G[C>T]T",
    "T[C>T]A",
    "T[C>T]C",
    "T[C>T]G",
    "T[C>T]T",
    "A[T>A]A",
    "A[T>A]C",
    "A[T>A]G",
    "A[T>A]T",
    "C[T>A]A",
    "C[T>A]C",
    "C[T>A]G",
    "C[T>A]T",
    "G[T>A]A",
    "G[T>A]C",
    "G[T>A]G",
    "G[T>A]T",
    "T[T>A]A",
    "T[T>A]C",
    "T[T>A]G",
    "T[T>A]T",
    "A[T>C]A",
    "A[T>C]C",
    "A[T>C]G",
    "A[T>C]T",
    "C[T>C]A",
    "C[T>C]C",
    "C[T>C]G",
    "C[T>C]T",
    "G[T>C]A",
    "G[T>C]C",
    "G[T>C]G",
    "G[T>C]T",
    "T[T>C]A",
    "T[T>C]C",
    "T[T>C]G",
    "T[T>C]T",
    "A[T>G]A",
    "A[T>G]C",
    "A[T>G]G",
    "A[T>G]T",
    "C[T>G]A",
    "C[T>G]C",
    "C[T>G]G",
    "C[T>G]T",
    "G[T>G]A",
    "G[T>G]C",
    "G[T>G]G",
    "G[T>G]T",
    "T[T>G]A",
    "T[T>G]C",
    "T[T>G]G",
    "T[T>G]T"
  ]
}
```

96 distinct channels, the first of which is `A[C>A]A` (TestSpec D145).

## Performance

- **Time Complexity:** O(96) constant
- **Space Complexity:** O(96) constant

## References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).
- Alexandrov, L. B. et al. (2013). Deciphering signatures of mutational processes operative in human cancer. *Cell Reports* 3(1):246-259.

## See Also

- [classify_sbs_context](classify_sbs_context.md), [build_sbs96_catalog](build_sbs96_catalog.md)
