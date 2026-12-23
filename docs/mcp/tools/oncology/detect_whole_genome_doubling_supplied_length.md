# detect_whole_genome_doubling_supplied_length

Whole-genome-doubling call against the interrogated span (facets-suite).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `detect_whole_genome_doubling_supplied_length` |
| **Title** | Oncology — Detect Whole-Genome Doubling (Supplied Length) |
| **Method ID** | `OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength` |
| **Binding** | `OncologyTools.DetectWholeGenomeDoublingSuppliedLength` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

This is the facets-suite call itself: `calculate_fraction_cna` passes `get_sample_genome(segs)` — per chromosome `max(end) - min(start)` of that chromosome's segments — to `is_genome_doubled`, so the denominator is the span the sample was interrogated over. An unsegmented gap between the first and the last segment of a chromosome therefore counts toward the genome but not toward the elevated length. At least one autosomal segment is required: facets-suite divides 0 by 0 and returns `NA`, which this tool reports as an error instead.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.DetectWholeGenomeDoublingSuppliedLength`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S078 / D078)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Allele-specific copy-number segments; at least one autosomal segment is required, start <= end and copy numbers >= 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isWholeGenomeDoubled` | boolean | Whether more than half the interrogated autosomal span has major copy number >= 2. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; no autosomal segment at all (the fraction would be 0/0, facets-suite NA); an empty chromosome label; a segment whose end is before its start; a negative copy number. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: The whole interrogated span is doubled

**User Prompt:**
> Is the region I sequenced whole-genome doubled?

**Expected Tool Call:**

```json
{
  "tool": "detect_whole_genome_doubling_supplied_length",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 100000000,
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
  "isWholeGenomeDoubled": true
}
```

The single segment is both the numerator and the whole denominator, so the elevated fraction is 1.0.

### Example 2: One third of the span is doubled

**Expected Tool Call:**

```json
{
  "tool": "detect_whole_genome_doubling_supplied_length",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 50000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr1",
        "start": 50000000,
        "end": 150000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      }
    ]
  }
}
```

**Response:**

```json
{
  "isWholeGenomeDoubled": false
}
```

The interrogated span of chr1 is max(end) - min(start) = 149,999,999 bp and the elevated length is 49,999,999 bp, a third of it.

## Performance

- **Time Complexity:** O(n) in the segments
- **Space Complexity:** O(chromosomes)

## References

- MSKCC facets-suite, `R/copy-number-scores.R` (`is_genome_doubled`, `calculate_fraction_cna`).
- Bielski, C. M. et al. (2018). Genome doubling shapes the evolution and prognosis of advanced cancers. *Nature Genetics* 50(8):1189-1195.

## See Also

- [detect_whole_genome_doubling](detect_whole_genome_doubling.md), [ascat_genome_metrics](ascat_genome_metrics.md)
