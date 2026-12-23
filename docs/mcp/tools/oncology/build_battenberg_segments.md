# build_battenberg_segments

Turn segmented SNPs and logR probes into Battenberg segments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `build_battenberg_segments` |
| **Title** | Oncology — Build Battenberg Segments |
| **Method ID** | `OncologyAnalyzer.BuildBattenbergSegments` |
| **Binding** | `OncologyTools.BuildBattenbergSegments` |
| **Backing unit** | ONCO-ASCAT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

The bridge between [segment_phased_baf](segment_phased_baf.md) and the fitting tools: a run of SNPs with the same BAFseg inside one chromosome becomes one segment, which carries the mean logR of the probes that fall inside it and the phased SNP BAFs the fitting tools resample. Probes with an infinite logR are dropped, and a segment with no usable probe is given logR 0, as Battenberg does. TestSpec 5.5 sources the unit's t1 input to 3 segments at logR -0.0003 / 0.1501 / -0.1995 with the infinite probe dropped.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.PurityPloidy.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.PurityPloidy.cs) (`OncologyTools.BuildBattenbergSegments`)
- Library source: [OncologyAnalyzer.CopyNumberPloidy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs) (`OncologyAnalyzer.BuildBattenbergSegments`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S017 / D017)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segmentedSnps` | object[] | Yes | Segmented SNPs as returned by segment_phased_baf; BAFs are fractions in [0, 1]. |
| `logR` | object[] | Yes | LogR probes of the same sample, in genome order. |

## Output Schema

The tool returns a JSON **array**: one segment per BAFseg run, in genome order, with its phased SNP BAFs. Each element carries these fields.

| Field | Type | Description |
|-------|------|-------------|
| `segment` | object | The segment summary (logR level and BAFseg). |
| `phasedSnpBafs` | number[] | The segment's phased SNP BAFs (Battenberg BAFke), each a fraction in [0, 1]; may be empty. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null SNP or probe list, or a null entry; an empty chromosome label; a BAF outside [0, 1] that is not NaN. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two BAFseg runs, one of them without probes

**User Prompt:**
> Build the Battenberg segments from these SNPs and probes.

**Expected Tool Call:**

```json
{
  "tool": "build_battenberg_segments",
  "arguments": {
    "segmentedSnps": [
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
        "chromosome": "chr2",
        "position": 1000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      },
      {
        "chromosome": "chr2",
        "position": 2000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      },
      {
        "chromosome": "chr2",
        "position": 3000,
        "baf": 0.75,
        "bafPhased": 0.75,
        "bafSegment": 0.75
      }
    ],
    "logR": [
      {
        "chromosome": "chr1",
        "position": 1500,
        "logR": 0.0
      },
      {
        "chromosome": "chr1",
        "position": 2500,
        "logR": 0.0
      }
    ]
  }
}
```

**Response:**

```json
[
  {
    "segment": {
      "chromosome": "chr1",
      "start": 1000,
      "end": 3000,
      "locusCount": 3,
      "meanLogR": 0.0,
      "meanBaf": 0.5
    },
    "phasedSnpBafs": [0.5, 0.5, 0.5]
  },
  {
    "segment": {
      "chromosome": "chr2",
      "start": 1000,
      "end": 3000,
      "locusCount": 3,
      "meanLogR": 0.0,
      "meanBaf": 0.75
    },
    "phasedSnpBafs": [0.75, 0.75, 0.75]
  }
]
```

The chr1 run takes the mean of its two probes and the chr2 run has no probe at all, so Battenberg gives it logR 0. The sourced t1 oracle (3 segments, logR -0.0003 / 0.1501 / -0.1995) is pinned in TestSpec 5.5.

## Performance

- **Time Complexity:** O(SNPs + probes)
- **Space Complexity:** O(SNPs)

## References

- Nik-Zainal, S. et al. (2012). The life history of 21 breast cancers. *Cell* 149(5):994-1007 (Battenberg).
- Wedge-lab/battenberg (57a8f7e): `R/fitcopynumber.R` (`determine_copynumber`, `merge_segments`, `mask_high_cn_segments`, `callSubclones`) and `R/fastPCF.R`.

## See Also

- [segment_phased_baf](segment_phased_baf.md), [fit_subclonal_copy_number_bootstrap](fit_subclonal_copy_number_bootstrap.md), [call_battenberg_subclones](call_battenberg_subclones.md)
