# classify_sbs_context

Name the COSMIC SBS96 channel of a substitution in its trinucleotide context.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `classify_sbs_context` |
| **Title** | Oncology — Classify SBS96 Context |
| **Method ID** | `OncologyAnalyzer.ClassifySbsContext` |
| **Binding** | `OncologyTools.ClassifySbsContext` |
| **Backing unit** | ONCO-SIG-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Folds a single-base substitution onto the pyrimidine strand and renders it as `5'[REF>ALT]3'`. A purine reference base (A or G) is reverse-complemented together with its flanks, so the reported channel always has C or T as the reference base. TestSpec D048 pins (A, C, A, A) -> `A[C>A]A` and (T, G, T, A) -> `T[C>A]A`.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.Signatures.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Signatures.cs) (`OncologyTools.ClassifySbsContext`)
- Library source: [OncologyAnalyzer.Signatures.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs) (`OncologyAnalyzer.ClassifySbsContext`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S048 / D048)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fivePrime` | string | Yes | The 5' flanking base: A, C, G or T. |
| `referenceBase` | string | Yes | The substituted reference base: A, C, G or T. |
| `alternateBase` | string | Yes | The alternate base: A, C, G or T, different from the reference base. |
| `threePrime` | string | Yes | The 3' flanking base: A, C, G or T. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `channel` | string | The COSMIC SBS96 channel, e.g. A[C>A]A. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | A base that is not a single A, C, G or T; an alternate base equal to the reference base. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Pyrimidine reference (TestSpec D048)

**User Prompt:**
> Which SBS96 channel is a C>A substitution with A on both sides?

**Expected Tool Call:**

```json
{
  "tool": "classify_sbs_context",
  "arguments": {
    "fivePrime": "A",
    "referenceBase": "C",
    "alternateBase": "A",
    "threePrime": "A"
  }
}
```

**Response:**

```json
{
  "channel": "A[C>A]A"
}
```

### Example 2: Purine reference folded onto the pyrimidine strand (TestSpec D048)

**Expected Tool Call:**

```json
{
  "tool": "classify_sbs_context",
  "arguments": {
    "fivePrime": "T",
    "referenceBase": "G",
    "alternateBase": "T",
    "threePrime": "A"
  }
}
```

**Response:**

```json
{
  "channel": "T[C>A]A"
}
```

G>T is reverse-complemented to C>A and the flanks swap and complement.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* 578:94-101 (COSMIC Mutational Signatures v3.4).
- Alexandrov, L. B. et al. (2013). Deciphering signatures of mutational processes operative in human cancer. *Cell Reports* 3(1):246-259.
- Bergstrom, E. N. et al. (2019). SigProfilerMatrixGenerator. *BMC Genomics* 20:685.

## See Also

- [list_sbs96_channels](list_sbs96_channels.md), [build_sbs96_catalog](build_sbs96_catalog.md)
