# ascat_genome_metrics

ASCAT ascat.metrics: allele modes, WGD status, GI and LOH fraction.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `ascat_genome_metrics` |
| **Title** | Oncology — ASCAT Genome Metrics |
| **Method ID** | `OncologyAnalyzer.ComputeAscatGenomeMetrics` |
| **Binding** | `OncologyTools.AscatGenomeMetrics` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Reproduces the `WGD`, `GI`, `LOH`, `mode_minA` and `mode_majA` columns of ASCAT's `ascat.metrics`. The modes are the size-weighted modal allele copy numbers with values above 5 capped at 5 (`modeAllele`: `y[y>5]=5`), ties going to the smaller value. The WGD label follows the major mode: `0` at 1, `1` at 2, `1+` at 3-5, `NA` at 0 — and at `NA` the GI is undefined and reaches the model as JSON `null` (Evidence INV-7). GI is the fraction of the autosomal genome away from the baseline state (1:1 without WGD, 2:2 with it) and LOH the fraction with minor copy number 0, both rounded to four decimals as ASCAT does. TestSpec 5.5 sources `mode_minA` 1 and `mode_majA` 2 for the unit's G1 profile.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.AscatGenomeMetrics`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.ComputeAscatGenomeMetrics`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S008 / D008)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Allele-specific copy-number segments; at least one autosomal segment is required, start <= end and copy numbers >= 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `modeMinorAllele` | integer | ASCAT mode_minA: size-weighted modal minor allele copy number, capped at 5. |
| `modeMajorAllele` | integer | ASCAT mode_majA: size-weighted modal major allele copy number, capped at 5. |
| `wgdStatus` | string | Status name: NoWgd, Wgd, WgdPlus or NotAvailable. |
| `wgdLabel` | string | ASCAT's WGD label: "0", "1", "1+" or "NA". |
| `genomicInstability` | number \| null | ASCAT GI: autosomal fraction away from the baseline state, rounded to four decimals; null when the WGD status is NotAvailable. |
| `lossOfHeterozygosity` | number \| null | ASCAT LOH: autosomal fraction with minor copy number 0, rounded to four decimals; null when not finite. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; no autosomal segment at all; an empty chromosome label; a segment whose end is before its start; a negative copy number. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A 2:1 profile (TestSpec 5.5: mode_minA 1, mode_majA 2)

**User Prompt:**
> Give me the ASCAT metrics of this profile.

**Expected Tool Call:**

```json
{
  "tool": "ascat_genome_metrics",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 200000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      }
    ]
  }
}
```

**Response:**

```json
{
  "modeMinorAllele": 1,
  "modeMajorAllele": 2,
  "wgdStatus": "Wgd",
  "wgdLabel": "1",
  "genomicInstability": 1.0,
  "lossOfHeterozygosity": 0.0
}
```

The modal alleles are 1 and 2, so ASCAT labels the sample WGD `1`; with that label the baseline state is 2:2, which no segment occupies, so GI is 1.0, and no segment has minor copy number 0, so LOH is 0.0.

## Performance

- **Time Complexity:** O(n) in the segments
- **Space Complexity:** O(1) (modes capped at 5)

## References

- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- Ross, E. M. et al. (2021). Allele-specific multi-sample copy number segmentation in ASCAT. *Bioinformatics* 37(13):1909-1911.
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [detect_whole_genome_doubling](detect_whole_genome_doubling.md), [estimate_tumor_ploidy](estimate_tumor_ploidy.md), [fit_purity_ploidy](fit_purity_ploidy.md)
