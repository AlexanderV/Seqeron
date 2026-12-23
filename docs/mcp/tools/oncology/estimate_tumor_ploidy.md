# estimate_tumor_ploidy

Length- or probe-weighted mean total copy number of a profile.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `estimate_tumor_ploidy` |
| **Title** | Oncology — Estimate Tumor Ploidy |
| **Method ID** | `OncologyAnalyzer.EstimatePloidy` |
| **Binding** | `OncologyTools.EstimateTumorPloidy` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The weighted mean of `major + minor` over the profile. By default each segment is weighted by its length in base pairs (Patchwork); supplying one probe count per segment replaces that with the probe weighting ASCAT uses, which matches a profile whose segments carry very different probe densities. Every segment must have a positive length. TestSpec D090 pins copy numbers 2 (1:1), 4 (2:2) and 3 (2:1) over 100 / 100 / 50 Mb to a ploidy of 3.0.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.EstimateTumorPloidy`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.EstimatePloidy`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S090 / D090)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Allele-specific copy-number segments; start < end and copy numbers >= 0. |
| `probeCounts` | integer[] | No | Probe count per segment (>= 1), one per segment; omit for the length weighting. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ploidy` | number | The weighted mean total copy number. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; an empty chromosome label; a segment whose end is at or before its start; a negative copy number; a probe-count array that is not one entry per segment or holds a count below 1. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Length-weighted mean of three segments (TestSpec D090)

**User Prompt:**
> What is the ploidy of this copy-number profile?

**Expected Tool Call:**

```json
{
  "tool": "estimate_tumor_ploidy",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 0,
        "end": 100000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr2",
        "start": 0,
        "end": 100000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr3",
        "start": 0,
        "end": 50000000,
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
  "ploidy": 3.0
}
```

(2 x 100 + 4 x 100 + 3 x 50) Mb / 250 Mb = 3.0 (TestSpec D090, ONCO-PLOIDY-001 M1).

### Example 2: Equal probe counts weight every segment alike

**Expected Tool Call:**

```json
{
  "tool": "estimate_tumor_ploidy",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 0,
        "end": 100000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr2",
        "start": 0,
        "end": 100000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr3",
        "start": 0,
        "end": 50000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      }
    ],
    "probeCounts": [1, 1, 1]
  }
}
```

**Response:**

```json
{
  "ploidy": 3.0
}
```

With one probe per segment the weighting becomes the plain mean of 2, 4 and 3, which is also 3.0 — the lengths no longer matter.

## Performance

- **Time Complexity:** O(n) in the segments
- **Space Complexity:** O(n)

## References

- Mayrhofer, M. et al. (2013). Patchwork: allele-specific copy number analysis of whole-genome sequenced tumor tissue. *Genome Medicine* 5(1):4.
- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT).

## See Also

- [detect_whole_genome_doubling](detect_whole_genome_doubling.md), [ascat_genome_metrics](ascat_genome_metrics.md), [fit_purity_ploidy](fit_purity_ploidy.md)
