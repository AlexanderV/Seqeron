# detect_whole_genome_doubling

Whole-genome-doubling call against the reference autosomal genome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `detect_whole_genome_doubling` |
| **Title** | Oncology — Detect Whole-Genome Doubling |
| **Method ID** | `OncologyAnalyzer.DetectWholeGenomeDoubling` |
| **Binding** | `OncologyTools.DetectWholeGenomeDoubling` |
| **Backing unit** | ONCO-PLOIDY-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The facets-suite rule `frac_elevated_mcn = sum(length where mcn >= 2) / G` and `wgd = frac_elevated_mcn > 0.5`, with `mcn = max(major, minor)` and `G` the autosomal length of the reference assembly's UCSC `chrom.sizes` table. Only autosomal segments (chr1-22, with or without the `chr` prefix) enter the numerator; sex chromosomes and contigs are ignored. Because the denominator is the whole assembly, a partial profile is judged against the whole genome — for the facets-suite behaviour on an interrogated subset use [detect_whole_genome_doubling_supplied_length](detect_whole_genome_doubling_supplied_length.md). An empty profile is not doubled. TestSpec 5.5 sources the rule: WGD when more than 50 % of the genome has major copy number >= 2.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.DetectWholeGenomeDoubling`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.DetectWholeGenomeDoubling`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S077 / D077)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | object[] | Yes | Allele-specific copy-number segments; start <= end and copy numbers >= 0. An empty profile is not doubled. |
| `genome` | string | No | Reference assembly of the autosomal genome length, case-insensitive: GRCh38 (default) or GRCh37. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isWholeGenomeDoubled` | boolean | Whether more than half the reference autosomal genome has major copy number >= 2. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null segment list or null entry; an empty chromosome label; a segment whose end is before its start; a negative copy number; a genome name that is neither GRCh38 nor GRCh37. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: A doubled profile over the eight largest autosomes

**User Prompt:**
> Is this tumour whole-genome doubled?

**Expected Tool Call:**

```json
{
  "tool": "detect_whole_genome_doubling",
  "arguments": {
    "segments": [
      {
        "chromosome": "chr1",
        "start": 1,
        "end": 240000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr2",
        "start": 1,
        "end": 235000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr3",
        "start": 1,
        "end": 190000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr4",
        "start": 1,
        "end": 185000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr5",
        "start": 1,
        "end": 178000000,
        "majorCopyNumber": 3,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr6",
        "start": 1,
        "end": 168000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      },
      {
        "chromosome": "chr7",
        "start": 1,
        "end": 155000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 1
      },
      {
        "chromosome": "chr8",
        "start": 1,
        "end": 140000000,
        "majorCopyNumber": 2,
        "minorCopyNumber": 2
      }
    ],
    "genome": "GRCh38"
  }
}
```

**Response:**

```json
{
  "isWholeGenomeDoubled": true
}
```

The eight segments carry major copy number >= 2 over about 1.49 Gb, which is about 52 % of the GRCh38 autosomal genome — above the strict one-half threshold.

### Example 2: A single doubled segment is not a doubled genome

**Expected Tool Call:**

```json
{
  "tool": "detect_whole_genome_doubling",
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
  "isWholeGenomeDoubled": false
}
```

About 100 Mb of the GRCh38 autosomal genome is a few per cent, far below one half; the same segments judged against their own interrogated span are doubled, which is what the supplied-length tool reports.

## Performance

- **Time Complexity:** O(n) in the segments
- **Space Complexity:** O(1)

## References

- Bielski, C. M. et al. (2018). Genome doubling shapes the evolution and prognosis of advanced cancers. *Nature Genetics* 50(8):1189-1195.
- MSKCC facets-suite, `R/copy-number-scores.R` (`is_genome_doubled`, `calculate_fraction_cna`).

## See Also

- [detect_whole_genome_doubling_supplied_length](detect_whole_genome_doubling_supplied_length.md), [ascat_genome_metrics](ascat_genome_metrics.md), [estimate_tumor_ploidy](estimate_tumor_ploidy.md)
