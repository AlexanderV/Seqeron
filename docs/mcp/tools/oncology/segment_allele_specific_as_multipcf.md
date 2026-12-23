# segment_allele_specific_as_multipcf

Joint allele-specific segmentation of a cohort over one shared probe set.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `segment_allele_specific_as_multipcf` |
| **Title** | Oncology — Segment Allele-Specific (asmultipcf) |
| **Method ID** | `OncologyAnalyzer.SegmentAlleleSpecificAsMultiPcf` |
| **Binding** | `OncologyTools.SegmentAlleleSpecificAsMultipcf` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Unlike the per-sample runners, `ascat.asmultipcf` segments the cohort jointly: one shared germline genotype vector, one shared probe set and one set of breakpoints that every returned segmentation shares, which is what multi-region or longitudinal samples of one patient need. Sample weights of length S or 2S, the Exact or Fast PCF algorithm and breakpoint refinement are the options of ASCAT's own function.

> **Contract-only row.** TestSpec 5.5 marks this tool contract-only: the numeric multi-sample oracle is generated from the MINSTD cohort of ONCO-ASCAT-001 and is pinned in that unit, while the MCP fixture pins the published contract instead (segments tile every probe, one shared germline vector, BAF `NaN` exactly at homozygous probes, a large penalty collapses each chromosome to one segment, and the documented rejections).

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.SegmentAlleleSpecificAsMultipcf`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.SegmentAlleleSpecificAsMultiPcf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S172 / D172)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array[] | Yes | One locus list per sample, all over the same probe set and in genome order; at least two samples. |
| `germlineHeterozygous` | boolean[] | No | One shared germline genotype per probe (true = heterozygous); omit for all heterozygous. |
| `penalty` | number | No | Joint PCF penalty gamma per breakpoint (> 0, finite); ASCAT's default is 70. |
| `options` | object | No | Optional sample weights (length S or 2S, non-negative), PCF algorithm (Exact or Fast) and breakpoint refinement. |

## Output Schema

The tool returns a JSON **array**: one segmentation per sample, in input order, all sharing the breakpoints. Each element carries these fields.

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
| 1001 | Null sample list, null sample or null locus; fewer than two samples; samples that do not carry the same probes; an empty chromosome label; an infinite logR; a BAF outside [0, 1] that is not NaN; a penalty that is zero, negative or not finite; a weight vector whose length is neither S nor 2S or which holds a negative or non-finite weight; an unknown algorithm name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two samples over one shared probe set (contract example)

**User Prompt:**
> Segment these two samples jointly.

**Expected Tool Call:**

```json
{
  "tool": "segment_allele_specific_as_multipcf",
  "arguments": {
    "samples": [
      [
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
        }
      ],
      [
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
        }
      ]
    ],
    "germlineHeterozygous": [true, true, true],
    "penalty": 70.0
  }
}
```

**Response:**

```json
[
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
      }
    ],
    "germlineHeterozygous": [true, true, true],
    "segmentedLogR": [0.0, 0.0, 0.0],
    "segmentedBaf": [0.5, 0.5, 0.5],
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1000,
        "end": 3000,
        "locusCount": 3,
        "heterozygousLocusCount": 3,
        "meanLogR": 0.0,
        "meanBaf": 0.5
      }
    ]
  },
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
      }
    ],
    "germlineHeterozygous": [true, true, true],
    "segmentedLogR": [0.0, 0.0, 0.0],
    "segmentedBaf": [0.5, 0.5, 0.5],
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1000,
        "end": 3000,
        "locusCount": 3,
        "heterozygousLocusCount": 3,
        "meanLogR": 0.0,
        "meanBaf": 0.5
      }
    ]
  }
]
```

The joint fit of two flat samples has no breakpoint, so each sample gets the same single segment. This row is contract-only in the TestSpec: the numeric multi-sample oracle lives in ONCO-ASCAT-001, not here.

## Performance

- **Time Complexity:** O(S x n^2) worst case
- **Space Complexity:** O(S x n)

## References

- Nilsen, G. et al. (2012). Copynumber: efficient algorithms for single- and multi-track copy number segmentation. *BMC Genomics* 13:591 (PCF / ASPCF).
- Ross, E. M. et al. (2021). Allele-specific multi-sample copy number segmentation in ASCAT. *Bioinformatics* 37(13):1909-1911.
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md), [segment_allele_specific_aspcf_samples](segment_allele_specific_aspcf_samples.md), [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md)
