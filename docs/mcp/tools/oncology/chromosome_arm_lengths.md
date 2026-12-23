# chromosome_arm_lengths

Centromere boundaries and p/q arm lengths of every chromosome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `chromosome_arm_lengths` |
| **Title** | Oncology — Chromosome Arm Lengths |
| **Method ID** | `OncologyAnalyzer.GetChromosomeArms` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ChromosomeArmLengths` |
| **Backing unit** | ONCO-CNA-002 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Returns one entry per chromosome (1 to 22, X and Y) with the centromere start and end, the p-arm end, the total sequence length and the two arm lengths. The arm lengths are what the GISTIC2 broad-length cut-off of `is_focal_amplification` compares a segment against.

The centromere is an interval rather than a point, so the p arm ends at `pArmEnd` while the q arm starts at `centromereEnd`; the two arm lengths therefore do not add up to the chromosome length.

## Core Documentation Reference

- MCP binding: [OncologyTools.CopyNumber.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CopyNumber.cs) (`OncologyTools.ChromosomeArmLengths`)
- Library member: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.GetChromosomeArms`)
- Algorithm doc: [Tumor_Ploidy_Estimation.md](../../../algorithms/Oncology/Tumor_Ploidy_Estimation.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CNA-002-Evidence.md](../../../Evidence/ONCO-CNA-002-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S043 / D043 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome` | string | Yes | Reference assembly, case-insensitive: GRCh38 or GRCh37. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `arms` | array | One entry per chromosome, in assembly order 1 to 22, X, Y. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown reference assembly; the allowed names are listed in the message. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: GRCh38 arms (first entry shown)

**User Prompt:**
> How long are the two arms of chromosome 1 in GRCh38?

**Expected Tool Call:**

```json
{
  "tool": "chromosome_arm_lengths",
  "arguments": {
    "genome": "GRCh38"
  }
}
```

**Response:**

```json
{
  "arms": [
    {
      "chromosome": "1",
      "centromereStart": 121700000,
      "pArmEnd": 123400000,
      "centromereEnd": 125100000,
      "length": 248956422,
      "pArmLength": 123400000,
      "qArmLength": 125556422
    }
  ]
}
```

TestSpec D043 (ONCO-CNA-002 F55): the real result holds 24 entries (1 to 22, X and Y); only chromosome 1 is shown here. Its p arm is 123,400,000 bp and its q arm 125,556,422 bp, the chromosome length minus the centromere end.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- UCSC Genome Browser. `cytoBand` / `centromeres` tracks of hg38 and hg19.
- NCBI / Genome Reference Consortium. GRCh38.p14 and GRCh37.p13 assembly reports (chromosome sequence lengths).

## See Also

- [autosome_lengths](autosome_lengths.md)
- [is_focal_amplification](is_focal_amplification.md)
