# autosome_lengths

Reference lengths of autosomes 1 to 22 for GRCh38 or GRCh37.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `autosome_lengths` |
| **Title** | Oncology — Autosome Lengths |
| **Method ID** | `OncologyAnalyzer.GetAutosomeLengths` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AutosomeLengths` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Returns the 22 autosome sequence lengths of the named assembly, in chromosome order 1 to 22. These are the lengths the ploidy and arm-fraction calculations of this server weight segments by.

The assembly name is matched case-insensitively; an unknown name is rejected with the allowed names listed in the message (Evidence D-3).

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.AutosomeLengths`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.GetAutosomeLengths`)
- Algorithm doc: [Tumor_Ploidy_Estimation.md](../../../algorithms/Oncology/Tumor_Ploidy_Estimation.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PLOIDY-001-Evidence.md](../../../Evidence/ONCO-PLOIDY-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S015 / D015 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome` | string | Yes | Reference assembly, case-insensitive: GRCh38 or GRCh37. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lengths` | array | The 22 autosome lengths in base pairs, in chromosome order 1 to 22. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown reference assembly; the allowed names are listed in the message. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: GRCh38 autosomes

**User Prompt:**
> What are the GRCh38 autosome lengths?

**Expected Tool Call:**

```json
{
  "tool": "autosome_lengths",
  "arguments": {
    "genome": "GRCh38"
  }
}
```

**Response:**

```json
{
  "lengths": [
    248956422,
    242193529,
    198295559,
    190214555,
    181538259,
    170805979,
    159345973,
    145138636,
    138394717,
    133797422,
    135086622,
    133275309,
    114364328,
    107043718,
    101991189,
    90338345,
    83257441,
    80373285,
    58617616,
    64444167,
    46709983,
    50818468
  ]
}
```

TestSpec D015 (ONCO-PLOIDY-001 M14): 22 values, chromosome 1 at 248,956,422 bp and chromosome 22 at 50,818,468 bp, summing to 2,875,001,522 bp.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- NCBI / Genome Reference Consortium. GRCh38.p14 and GRCh37.p13 assembly reports (chromosome sequence lengths).

## See Also

- [autosomal_genome_length](autosomal_genome_length.md)
- [chromosome_arm_lengths](chromosome_arm_lengths.md)
