# segment_phased_baf

Battenberg segment.baf.phased: block correction plus PCF segmentation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `segment_phased_baf` |
| **Title** | Oncology — Segment Phased BAF |
| **Method ID** | `OncologyAnalyzer.SegmentPhasedBaf` |
| **Binding** | `OncologyTools.SegmentPhasedBaf` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The first step of the Battenberg chain. Haplotype blocks are phased with their own PCF penalty (`phaseGamma`, `phaseKmin`): a block whose mean BAF sits below 0.5 is mirrored, which makes the track comparable across blocks. The corrected track is then segmented with the PCF dynamic programme (`gamma`, `kmin`) and every SNP receives its segment's level (`BAFseg`) beside its input and corrected BAF. Prior breakpoints are respected by both segmentations, and `noSegmentation` returns the corrected track alone. TestSpec 5.5 sources the unit's t1 track to 3 runs of 100 SNPs at BAFseg 0.49788217067718499 / 0.71850197553634598 / 0.58956708192825302.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.SegmentPhasedBaf`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.SegmentPhasedBaf`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S175 / D175)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `snps` | object[] | Yes | Phased SNPs in genome order; each BAF is a fraction in [0, 1]. |
| `options` | object | No | Optional PCF options: gamma, phaseGamma, kmin, phaseKmin, noSegmentation, the segment BAF statistic (Median, Mean, MedianUnlessExtreme) and prior breakpoints. |

## Output Schema

The tool returns a JSON **array**: one row per input SNP, in input order. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `chromosome` | string | Chromosome label of the SNP. |
| `position` | integer | SNP position in base pairs. |
| `baf` | number | The SNP's input BAF (a fraction in [0, 1], or NaN for R's NA). |
| `bafPhased` | number | The SNP's BAF after the haplotype-block correction (Battenberg BAFphased). |
| `bafSegment` | number | The segment's BAF level (Battenberg BAFseg); NaN where it was masked. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null SNP list or null entry; an empty chromosome label; a BAF outside [0, 1]; a gamma or phaseGamma that is not finite; a kmin or phaseKmin below 1; an unknown segment-BAF option name; a prior breakpoint with an empty chromosome label. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A balanced track keeps its level

**User Prompt:**
> Segment these phased BAFs.

**Expected Tool Call:**

```json
{
  "tool": "segment_phased_baf",
  "arguments": {
    "snps": [
      {
        "chromosome": "chr1",
        "position": 1000,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 2000,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 3000,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 4000,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 5000,
        "baf": 0.5
      },
      {
        "chromosome": "chr1",
        "position": 6000,
        "baf": 0.5
      }
    ]
  }
}
```

**Response:**

```json
[
  {
    "chromosome": "chr1",
    "position": 1000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  },
  {
    "chromosome": "chr1",
    "position": 2000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  },
  {
    "chromosome": "chr1",
    "position": 3000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  },
  {
    "chromosome": "chr1",
    "position": 4000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  },
  {
    "chromosome": "chr1",
    "position": 5000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  },
  {
    "chromosome": "chr1",
    "position": 6000,
    "baf": 0.5,
    "bafPhased": 0.5,
    "bafSegment": 0.5
  }
]
```

No block mean sits below 0.5, so nothing is mirrored, and a constant track has no breakpoint: every SNP keeps 0.5 as its phased and its segment BAF. The sourced t1 oracle (3 runs of 100 SNPs, BAFseg 0.49788217067718499 / 0.71850197553634598 / 0.58956708192825302) is pinned in TestSpec 5.5.

## Performance

- **Time Complexity:** O(n^2) worst case in the SNPs (PCF)
- **Space Complexity:** O(n)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Nilsen, G. et al. (2012). Copynumber: efficient algorithms for single- and multi-track copy number segmentation. *BMC Genomics* 13:591 (PCF / ASPCF).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [build_battenberg_segments](build_battenberg_segments.md), [call_battenberg_subclones](call_battenberg_subclones.md), [merge_battenberg_segments](merge_battenberg_segments.md)
