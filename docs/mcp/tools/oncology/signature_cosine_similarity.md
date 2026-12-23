# signature_cosine_similarity

Cosine similarity of two signature or catalogue vectors.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `signature_cosine_similarity` |
| **Title** | Oncology — Signature Cosine Similarity |
| **Method ID** | `OncologyAnalyzer.CosineSimilarity` |
| **Binding** | `OncologyTools.SignatureCosineSimilarity` |
| **Backing unit** | ONCO-SIG-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The similarity measure COSMIC uses to compare signatures. A zero vector has no direction, so the similarity is undefined and reaches the model as an explicit JSON `null` (Evidence INV-7). TestSpec D177 pins [1, 1] against [1, 0] to 0.70710678118654752 and [3, 4] against [6, 8] to 1.0, the second because the two vectors are collinear.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.SignatureCosineSimilarity`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.CosineSimilarity`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S177 / D177)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `a` | number[] | Yes | First vector, e.g. a 96-channel signature; finite values, at least one element. |
| `b` | number[] | Yes | Second vector of the same length as the first; finite values. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cosineSimilarity` | number \| null | Cosine similarity of the two vectors; null when a vector has no direction. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null vector; vectors of different length; an empty vector; a value that is not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Orthogonal-ish pair (TestSpec D177)

**Expected Tool Call:**

```json
{
  "tool": "signature_cosine_similarity",
  "arguments": {
    "a": [1.0, 1.0],
    "b": [1.0, 0.0]
  }
}
```

**Response:**

```json
{
  "cosineSimilarity": 0.7071067811865475
}
```

1 / sqrt(2) = 0.70710678118654752 (TestSpec D177).

### Example 2: Collinear pair (TestSpec D177)

**Expected Tool Call:**

```json
{
  "tool": "signature_cosine_similarity",
  "arguments": {
    "a": [3.0, 4.0],
    "b": [6.0, 8.0]
  }
}
```

**Response:**

```json
{
  "cosineSimilarity": 1.0
}
```

Scaling does not change direction, so the similarity is 1.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).

## See Also

- [fit_signatures](fit_signatures.md), [match_to_reference_signatures](match_to_reference_signatures.md)
