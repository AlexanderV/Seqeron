# segment_allele_specific_aspcf_samples

ascat.aspcf over several samples sharing one seeded random stream.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `segment_allele_specific_aspcf_samples` |
| **Title** | Oncology — Segment Allele-Specific (ASPCF, Samples) |
| **Method ID** | `OncologyAnalyzer.SegmentAlleleSpecificAspcfSamples` |
| **Binding** | `OncologyTools.SegmentAlleleSpecificAspcfSamples` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Each sample is segmented exactly as [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md) would, but the random stream is seeded once before the loop, as ASCAT's own runner does: the re-genotyping of the second male sample continues the stream the first one left, so the samples are NOT independent and their order matters (ASCAT's `selectsamples` order). Each sample brings its own loci, germline genotypes, sex model and germline BAF; the penalty is shared. TestSpec 5.5 sources each sample reproducing the single-sample oracle of M-ASPCF-1.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.SegmentAlleleSpecificAspcfSamples`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.SegmentAlleleSpecificAspcfSamples`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S174 / D174)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | object[] | Yes | The samples, each with its loci and one germline genotype per locus, in ASCAT's selectsamples order. |
| `seed` | integer | Yes | R set.seed value, set once before the sample loop; required, because the library default is the wall clock. |
| `penalty` | number | No | ASPCF penalty gamma per breakpoint (> 0, finite), shared by all samples; ASCAT's default is 70. |

## Output Schema

The tool returns a JSON **array**: one segmentation per sample, in input order. Each element carries these fields.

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
| 1001 | Null sample list, null entry or a sample whose loci are null; an empty chromosome label; an infinite logR; a BAF outside [0, 1] that is not NaN; a genotype or germline-BAF array that is not one entry per locus; a penalty that is zero, negative or not finite; a gender that is neither XX nor XY. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two samples over the same flat track

**User Prompt:**
> Segment both samples with one seeded stream.

**Expected Tool Call:**

```json
{
  "tool": "segment_allele_specific_aspcf_samples",
  "arguments": {
    "samples": [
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
        "germlineHeterozygous": [true, true, true]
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
        "germlineHeterozygous": [true, true, true]
      }
    ],
    "seed": 42,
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

Without a sex model no sample re-genotypes anything, so the shared stream is never drawn from and the two segmentations are identical. The sourced per-sample oracle is pinned in TestSpec 5.5.

## Performance

- **Time Complexity:** O(S x n^2) worst case
- **Space Complexity:** O(S x n)

## References

- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.
- Ross, E. M. et al. (2021). Allele-specific multi-sample copy number segmentation in ASCAT. *Bioinformatics* 37(13):1909-1911.
- Nilsen, G. et al. (2012). Copynumber: efficient algorithms for single- and multi-track copy number segmentation. *BMC Genomics* 13:591 (PCF / ASPCF).

## See Also

- [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md), [segment_allele_specific_as_multipcf](segment_allele_specific_as_multipcf.md), [fit_purity_ploidy_from_aspcf](fit_purity_ploidy_from_aspcf.md)
