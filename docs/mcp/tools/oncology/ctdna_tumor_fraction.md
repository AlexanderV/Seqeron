# ctdna_tumor_fraction

Tumour fraction of a plasma sample from its tracked reporters.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `ctdna_tumor_fraction` |
| **Title** | Oncology — ctDNA Tumour Fraction |
| **Method ID** | `OncologyAnalyzer.CtDnaTumorFraction` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CtdnaTumorFraction` |
| **Backing unit** | ONCO-CTDNA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Estimates the share of plasma cfDNA that comes from the tumour. A heterozygous mutation on a diploid background is carried by half of the tumour-derived molecules, so the tumour fraction is twice the mean variant allele fraction of the reporters.

Only the tumour (plasma) read counts take part; the matched-normal counts of the observation record are carried for context.

At least one reporter is required - the fraction is undefined without one.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CtdnaTumorFraction`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CtDnaTumorFraction`)
- Algorithm doc: [CtDNA_Analysis.md](../../../algorithms/Oncology/CtDNA_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CTDNA-001-Evidence.md](../../../Evidence/ONCO-CTDNA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S060 / D060 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Plasma observations of the tracked reporters; at least one is required, the fraction is undefined without one. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tumorFraction` | number | Twice the mean plasma variant allele fraction. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No reporter was supplied. |
| 1001 | An observation has more mutant reads than covering reads. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two reporters at VAF 0.10 and 0.20

**User Prompt:**
> What tumour fraction do reporters at 10/100 and 20/100 reads imply?

**Expected Tool Call:**

```json
{
  "tool": "ctdna_tumor_fraction",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr1",
        "position": 100,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 10,
        "tumorTotalReads": 100,
        "normalAltReads": 0,
        "normalTotalReads": 100
      },
      {
        "chromosome": "chr2",
        "position": 200,
        "referenceAllele": "C",
        "alternateAllele": "G",
        "tumorAltReads": 20,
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
  "tumorFraction": 0.30000000000000004
}
```

TestSpec D060 (ONCO-CTDNA-001 M10): the mean VAF is 0.15 and the tumour fraction twice that; the trailing digits are the binary representation of 0.3.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(1)

## References

- Antonello, A. et al. (2024). Computational validation of clonal and subclonal copy number alterations from bulk tumour sequencing using CNAqc. *Genome Biology* 25:38.
- Newman, A. M. et al. (2014). An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage (CAPP-Seq). *Nature Medicine* 20(5):548-554.

## See Also

- [ctdna_mean_vaf](ctdna_mean_vaf.md)
- [ctdna_detection_probability](ctdna_detection_probability.md)
