# match_to_reference_signatures

Match de novo signatures to a reference catalogue by cosine similarity.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `match_to_reference_signatures` |
| **Title** | Oncology — Match to Reference Signatures |
| **Method ID** | `OncologyAnalyzer.MatchToReferenceSignatures` |
| **Binding** | `OncologyTools.MatchToReferenceSignatures` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

For every extracted signature the reference with the largest cosine similarity is reported, the `cos_sim_matrix` step of SigProfilerExtractor. With `oneToOne = false` (the library default) two extracted signatures may claim the same reference; with `oneToOne = true` the references are assigned greedily by descending similarity and each is used at most once. A similarity that is not finite reaches the model as `null` (Evidence INV-7).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.MatchToReferenceSignatures`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.MatchToReferenceSignatures`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S151 / D151)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `extractedSignatures` | number[][] | Yes | The extracted signatures, each with one finite non-negative weight per channel. |
| `referenceSignatures` | number[][] | Yes | The reference signatures, spanning the same channels as the extracted ones; at least one. |
| `oneToOne` | boolean | No | false (library default): every extracted signature takes its best reference, so two may share one. true: each reference is assigned at most once, greedily by similarity. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `matches` | object[] | One match per extracted signature, in input order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null matrix or null row; a ragged matrix; references that do not span the extracted signatures' channels; an empty reference catalogue. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Each extracted signature takes its cosine-nearest reference (TestSpec 5.5)

**User Prompt:**
> Which reference signature does each extracted signature match?

**Expected Tool Call:**

```json
{
  "tool": "match_to_reference_signatures",
  "arguments": {
    "extractedSignatures": [
      [1.0, 0.0],
      [0.0, 1.0]
    ],
    "referenceSignatures": [
      [1.0, 0.0],
      [0.0, 1.0]
    ]
  }
}
```

**Response:**

```json
{
  "matches": [
    {
      "extractedIndex": 0,
      "referenceIndex": 0,
      "cosineSimilarity": 1.0
    },
    {
      "extractedIndex": 1,
      "referenceIndex": 1,
      "cosineSimilarity": 1.0
    }
  ]
}
```

Each extracted signature equals one reference, so its cosine-nearest reference is that one at similarity 1 — the rule TestSpec 5.5 sources against `scipy.spatial.distance.cdist(metric = "cosine")`.

## Performance

- **Time Complexity:** O(extracted x references x channels)
- **Space Complexity:** O(extracted)

## References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).
- Islam, S. M. A. et al. (2022). Uncovering novel mutational signatures by de novo extraction with SigProfilerExtractor. *Cell Genomics* 2(11):100179.

## See Also

- [extract_signatures](extract_signatures.md), [signature_cosine_similarity](signature_cosine_similarity.md), [get_mutational_process](get_mutational_process.md)
