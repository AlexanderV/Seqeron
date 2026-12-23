# get_mutational_process

The curated COSMIC aetiology of a signature label.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `get_mutational_process` |
| **Title** | Oncology — Get Mutational Process |
| **Method ID** | `OncologyAnalyzer.GetMutationalProcess` |
| **Binding** | `OncologyTools.GetMutationalProcess` |
| **Backing unit** | ONCO-SIG-004 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Looks the label up in the curated COSMIC aetiology table of the library. The match is exact (no case folding, no prefix matching), and a label with no curated aetiology — including an unknown label — returns `Unknown`. TestSpec D115 pins SBS1 and SBS5 to `Aging`, SBS2 and SBS13 to `Apobec`, SBS4 to `TobaccoSmoking`, SBS7a to `UltravioletLight` and SBS6, SBS15, SBS20 and SBS26 to `MismatchRepairDeficiency`.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.GetMutationalProcess`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.GetMutationalProcess`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S115 / D115)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `signatureLabel` | string | Yes | The COSMIC signature label, e.g. SBS1; matched exactly. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `process` | string | The curated COSMIC aetiology name, or Unknown. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null, empty or whitespace signature label. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: APOBEC signature (TestSpec D115)

**User Prompt:**
> What mutational process does SBS2 stand for?

**Expected Tool Call:**

```json
{
  "tool": "get_mutational_process",
  "arguments": {
    "signatureLabel": "SBS2"
  }
}
```

**Response:**

```json
{
  "process": "Apobec"
}
```

### Example 2: Tobacco signature (TestSpec D115)

**Expected Tool Call:**

```json
{
  "tool": "get_mutational_process",
  "arguments": {
    "signatureLabel": "SBS4"
  }
}
```

**Response:**

```json
{
  "process": "TobaccoSmoking"
}
```

## Performance

- **Time Complexity:** O(1) table lookup
- **Space Complexity:** O(1)

## References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).
- COSMIC Mutational Signatures v3.4 (SBS proposed aetiologies).

## See Also

- [classify_mutational_process](classify_mutational_process.md), [match_to_reference_signatures](match_to_reference_signatures.md)
