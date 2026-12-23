# ctdna_mean_vaf

Unweighted mean plasma variant allele fraction of the tracked reporters.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `ctdna_mean_vaf` |
| **Title** | Oncology — ctDNA Mean VAF |
| **Method ID** | `OncologyAnalyzer.CtDnaMeanVaf` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CtdnaMeanVaf` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Averages the per-reporter variant allele fractions with equal weight. This is deliberately **not** depth-weighted: a deeply covered reporter does not dominate the mean. For the depth-weighted (read-pooled) aggregate use `integrated_mutant_allele_fraction` or `detect_mrd`.

At least one reporter is required.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CtdnaMeanVaf`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CtDnaMeanVaf`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S059 / D059 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Plasma observations of the tracked reporters; at least one is required, the mean is undefined without one. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `meanVaf` | number | Mean of the per-reporter plasma variant allele fractions. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No reporter was supplied. |
| 1001 | An observation has more mutant reads than covering reads. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Three reporters at 0.05, 0.30 and 0.01

**User Prompt:**
> What is the mean plasma VAF of reporters at 5/100, 30/100 and 1/100?

**Expected Tool Call:**

```json
{
  "tool": "ctdna_mean_vaf",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 5,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr2",
        "position": 200,
        "referenceAllele": "C",
        "alternateAllele": "G",
        "tumorAltReads": 30,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr3",
        "position": 300,
        "referenceAllele": "G",
        "alternateAllele": "A",
        "tumorAltReads": 1,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      }
    ]
  }
}
```

**Response:**

```json
{
  "meanVaf": 0.12
}
```

TestSpec D059 (ONCO-CTDNA-001 M9): (0.05 + 0.30 + 0.01) / 3.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [ctdna_tumor_fraction](ctdna_tumor_fraction.md)
- [integrated_mutant_allele_fraction](integrated_mutant_allele_fraction.md)
