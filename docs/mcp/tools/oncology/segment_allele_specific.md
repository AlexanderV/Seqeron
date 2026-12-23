# segment_allele_specific

ASPCF segmentation of a logR / BAF track, one summary per segment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `segment_allele_specific` |
| **Title** | Oncology — Segment Allele-Specific |
| **Method ID** | `OncologyAnalyzer.SegmentAlleleSpecific` |
| **Binding** | `OncologyTools.SegmentAlleleSpecific` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The compact entry point to ASCAT's allele-specific piecewise-constant fitting: the track is segmented by `ascat.aspcf` at penalty 70 and only the per-segment summaries come back. The three legacy parameters are a compatibility surface of an earlier greedy segmenter — they have no ASPCF meaning and the library ignores them, so changing them changes nothing. For the per-locus vectors, the germline genotypes and the male X re-genotyping use [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md). TestSpec D171 pins the unit's noisy step track to 2 segments with logR -0.023565 / 0.60321 and BAF 0.5 / 0.7512941.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.SegmentAlleleSpecific`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.SegmentAlleleSpecific`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S171 / D171)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | object[] | Yes | Per-locus measurements in genome order; logR must be finite and BAF a fraction in [0, 1]. |
| `logRChangeThreshold` | number | No | Legacy greedy logR threshold; ignored by the ASPCF segmentation (default 0.5). |
| `bafChangeThreshold` | number | No | Legacy greedy BAF threshold; ignored by the ASPCF segmentation (library default 0.1). |
| `minLociPerSegment` | integer | No | Legacy minimum loci per segment; ignored by the ASPCF segmentation (library default 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments` | object[] | One summary per segment, in genome order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null locus list or null entry; an empty chromosome label; a logR that is infinite; a BAF outside [0, 1]; loci of one chromosome that are not contiguous in the input. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A flat track collapses to one segment

**User Prompt:**
> Segment this logR / BAF track.

**Expected Tool Call:**

```json
{
  "tool": "segment_allele_specific",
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
    ]
  }
}
```

**Response:**

```json
{
  "segments": [
    {
      "chromosome": "chr1",
      "start": 1000,
      "end": 4000,
      "locusCount": 4,
      "meanLogR": 0.0,
      "meanBaf": 0.5
    }
  ]
}
```

Constant data has no breakpoint to find, so ASPCF returns a single segment whose level is the data itself. The sourced two-segment oracle (logR -0.023565 / 0.60321, BAF 0.5 / 0.7512941) is pinned in TestSpec D171.

## Performance

- **Time Complexity:** O(n^2) worst case in the loci (PCF dynamic programme)
- **Space Complexity:** O(n)

## References

- Nilsen, G. et al. (2012). Copynumber: efficient algorithms for single- and multi-track copy number segmentation. *BMC Genomics* 13:591 (PCF / ASPCF).
- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).
- VanLoo-lab/ascat: `R/ascat.aspcf.R`, `R/ascat.asmultipcf.R`, `R/ascat.runAscat.R`, `R/ascat.metrics.R`.

## See Also

- [segment_allele_specific_aspcf](segment_allele_specific_aspcf.md), [segment_allele_specific_aspcf_samples](segment_allele_specific_aspcf_samples.md), [fit_purity_ploidy](fit_purity_ploidy.md)
