# classify_mutational_process

Aggregate fitted exposures into active mutational processes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_mutational_process` |
| **Title** | Oncology — Classify Mutational Process |
| **Method ID** | `OncologyAnalyzer.ClassifyMutationalProcess` |
| **Binding** | `OncologyTools.ClassifyMutationalProcess` |
| **Backing unit** | ONCO-SIG-004 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Normalises the exposures by their sum, drops every signature whose normalised contribution is below `contributionCutoff` (the deconstructSigs `signature.cutoff` of 0.06), maps the survivors to their curated COSMIC aetiology with `get_mutational_process` and sums the contributions per process. A signature with no curated aetiology contributes to no process. TestSpec D047 pins SBS2 50, SBS13 30, SBS1 15 and SBS4 5: SBS4 normalises to 0.05, below the cut-off, so it is not active, and the remaining contributions are the raw exposures over 100.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.ClassifyMutationalProcess`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.ClassifyMutationalProcess`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S047 / D047)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `exposures` | object[] | Yes | The fitted exposures, each a COSMIC signature label with a finite non-negative exposure. |
| `contributionCutoff` | number | No | Normalised contribution a signature must exceed to count as active, in [0, 1); library default 0.06 (deconstructSigs signature.cutoff). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `activeProcesses` | object[] | The processes above the contribution cut-off. |
| `dominantProcess` | string | The process with the largest contribution. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null exposure list, null entry or null label; an empty label; a negative exposure; a contribution cut-off outside [0, 1). |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: APOBEC-dominant sample, SBS4 below the cut-off (TestSpec D047)

**User Prompt:**
> Which mutational processes are active given these signature exposures?

**Expected Tool Call:**

```json
{
  "tool": "classify_mutational_process",
  "arguments": {
    "exposures": [
      {
        "signature": "SBS2",
        "exposure": 50.0
      },
      {
        "signature": "SBS13",
        "exposure": 30.0
      },
      {
        "signature": "SBS1",
        "exposure": 15.0
      },
      {
        "signature": "SBS4",
        "exposure": 5.0
      }
    ]
  }
}
```

**Response:**

```json
{
  "activeProcesses": [
    {
      "process": "Apobec",
      "contribution": 0.8
    },
    {
      "process": "Aging",
      "contribution": 0.15
    }
  ],
  "dominantProcess": "Apobec"
}
```

The exposures sum to 100, so SBS4 normalises to 0.05, below the 0.06 deconstructSigs cut-off, and drops out; SBS2 + SBS13 aggregate to Apobec at 0.80 and SBS1 to Aging at 0.15 (TestSpec D047).

## Performance

- **Time Complexity:** O(n log n) (the active processes are ordered)
- **Space Complexity:** O(n)

## References

- Rosenthal, R. et al. (2016). deconstructSigs. *Genome Biology* 17:31.
- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).

## See Also

- [get_mutational_process](get_mutational_process.md), [fit_signatures](fit_signatures.md), [bootstrap_signature_exposures](bootstrap_signature_exposures.md)
