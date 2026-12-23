# autosomal_genome_length

Total length of autosomes 1 to 22 for GRCh38 or GRCh37.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `autosomal_genome_length` |
| **Title** | Oncology — Autosomal Genome Length |
| **Method ID** | `OncologyAnalyzer.GetAutosomalGenomeLength` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AutosomalGenomeLength` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The sum of the 22 autosome lengths, which is the denominator when a segment-weighted average ploidy is taken over the autosomal genome. Sex chromosomes are excluded, since their copy number depends on the sample's sex rather than on the tumour.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.AutosomalGenomeLength`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.GetAutosomalGenomeLength`)
- Algorithm doc: [Tumor_Ploidy_Estimation.md](../../../algorithms/Oncology/Tumor_Ploidy_Estimation.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PLOIDY-001-Evidence.md](../../../Evidence/ONCO-PLOIDY-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S014 / D014 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome` | string | Yes | Reference assembly, case-insensitive: GRCh38 or GRCh37. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `length` | integer | Total autosomal length in base pairs. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown reference assembly; the allowed names are listed in the message. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: GRCh38

**User Prompt:**
> How long is the autosomal genome in GRCh38?

**Expected Tool Call:**

```json
{
  "tool": "autosomal_genome_length",
  "arguments": {
    "genome": "GRCh38"
  }
}
```

**Response:**

```json
{
  "length": 2875001522
}
```

TestSpec D014 (ONCO-PLOIDY-001 M16): the sum of the 22 GRCh38 autosome lengths.

### Example 2: GRCh37

**Expected Tool Call:**

```json
{
  "tool": "autosomal_genome_length",
  "arguments": {
    "genome": "GRCh37"
  }
}
```

**Response:**

```json
{
  "length": 2881033286
}
```

TestSpec D014 (ONCO-PLOIDY-001 M16).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- NCBI / Genome Reference Consortium. GRCh38.p14 and GRCh37.p13 assembly reports (chromosome sequence lengths).

## See Also

- [autosome_lengths](autosome_lengths.md)
- [chromosome_arm_lengths](chromosome_arm_lengths.md)
