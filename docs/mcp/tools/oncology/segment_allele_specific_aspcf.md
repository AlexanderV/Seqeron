# segment_allele_specific_aspcf

ASCAT ascat.aspcf of one sample with the per-locus segmented logR and BAF.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `segment_allele_specific_aspcf` |
| **Title** | Oncology — Segment Allele-Specific (ASPCF) |
| **Method ID** | `OncologyAnalyzer.SegmentAlleleSpecificAspcf` |
| **Binding** | `OncologyTools.SegmentAlleleSpecificAspcf` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The full `ascat.aspcf` surface: the loci, the germline genotypes after any re-genotyping, the segmented logR and BAF vectors (NaN where ASCAT's own vector holds `NA`) and the segments. Germline-homozygous loci carry no BAF, so they contribute to the logR only. With a sex model the male X non-PAR loci are re-genotyped, which draws from R's random stream — hence the required `seed`: the library's own default is the wall clock, which would make two identical calls differ (Evidence D-5 / ASM-7). The segmentation is accepted back unchanged by [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.SegmentAlleleSpecificAspcf`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.SegmentAlleleSpecificAspcf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S173 / D173)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | object[] | Yes | Per-locus measurements in genome order; logR finite or NaN (R's NA) and BAF a fraction in [0, 1] or NaN. |
| `penalty` | number | Yes | ASPCF penalty gamma per breakpoint (> 0, finite); ASCAT's default is 70. |
| `seed` | integer | Yes | R set.seed value of the male X non-PAR re-genotyping; required, because the library default is the wall clock. |
| `germlineHeterozygous` | boolean[] | No | Germline genotype per locus (true = heterozygous), one per locus; omit for all heterozygous. |
| `sexModel` | object | No | Sex model of the male X non-PAR re-genotyping (gender XX or XY with an optional interval); omit for no re-genotyping. |
| `germlineBaf` | number[] | No | Germline BAF per locus used by the re-genotyping, one per locus; omit for ASCAT's sample() branch. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `loci` | object[] | The loci that were segmented, in input order. |
| `germlineHeterozygous` | boolean[] | Germline genotype per locus after any re-genotyping (true = heterozygous). |
| `segmentedLogR` | number[] | Segmented logR per locus; NaN is R's NA, as in ASCAT's own vector. |
| `segmentedBaf` | number[] | Segmented BAF per locus; NaN is R's NA (a homozygous or dropped probe). |
| `segments` | object[] | The segments, in genome order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null locus list or null entry; an empty chromosome label; an infinite logR; a BAF outside [0, 1] that is not NaN; a penalty that is zero, negative or not finite; a genotype or germline-BAF array that is not one entry per locus; a gender that is neither XX nor XY. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A flat track at ASCAT's default penalty

**User Prompt:**
> Run ASPCF on this track with seed 42.

**Expected Tool Call:**

```json
{
  "tool": "segment_allele_specific_aspcf",
  "arguments": {
    "loci": [
      {
        "chromosome": "chr1",
        "position": 1000,
        "logR": 0.0,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 2000,
        "logR": 0.0,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 3000,
        "logR": 0.0,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 4000,
        "logR": 0.0,
        "baf": 0.5
      }
    ],
    "penalty": 70.0,
    "seed": 42
  }
}
```

**Response:**

```json
{
  "loci": [
    {
      "chromosome": "chr1",
      "position": 1000,
      "logR": 0.0,
      "baf": 0.5
    },
    {
      "chromosome": "chr1",
      "position": 2000,
      "logR": 0.0,
      "baf": 0.5
    },
    {
      "chromosome": "chr1",
      "position": 3000,
      "logR": 0.0,
      "baf": 0.5
    },
    {
      "chromosome": "chr1",
      "position": 4000,
      "logR": 0.0,
      "baf": 0.5
    }
  ],
  "germlineHeterozygous": [true, true, true, true],
  "segmentedLogR": [0.0, 0.0, 0.0, 0.0],
  "segmentedBaf": [0.5, 0.5, 0.5, 0.5],
  "segments": [
    {
      "chromosome": "chr1",
      "start": 1000,
      "end": 4000,
      "locusCount": 4,
      "heterozygousLocusCount": 4,
      "meanLogR": 0.0,
      "meanBaf": 0.5
    }
  ]
}
```

Constant data gives one segment whose segmented vectors repeat the data; every locus is heterozygous because no genotype vector was supplied. The sourced oracle for the unit's noisy step track (2 segments of 40 loci, logR -0.023564999999999999 / 0.60321000000000002, BAF 0.5 / 0.751294078749) is pinned in TestSpec D173.

## Performance

- **Time Complexity:** O(n^2) worst case in the loci
- **Space Complexity:** O(n)

## References

- Nilsen, G. et al. (2012). Copynumber: efficient algorithms for single- and multi-track copy number segmentation. *BMC Genomics* 13:591 (PCF / ASPCF).
- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [segment_allele_specific](segment_allele_specific.md), [segment_allele_specific_aspcf_samples](segment_allele_specific_aspcf_samples.md), [segment_allele_specific_as_multipcf](segment_allele_specific_as_multipcf.md), [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md)
