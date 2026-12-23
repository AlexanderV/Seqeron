# track_variants_over_time

MRD status of a series of plasma timepoints and the first positive one.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `track_variants_over_time` |
| **Title** | Oncology — Track MRD over Time |
| **Method ID** | `OncologyAnalyzer.TrackVariantsOverTime` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.TrackVariantsOverTime` |
| **Backing unit** | ONCO-MRD-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Longitudinal monitoring: `detect_mrd` is applied to every timepoint, in the order given, and the index of the first positive timepoint is reported. That index is what a surveillance report calls the molecular relapse, so the timepoints must be supplied chronologically.

`firstPositiveIndex` is -1 when no timepoint is positive.

Each timepoint's own panel is validated as in `detect_mrd`.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.TrackVariantsOverTime`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.TrackVariantsOverTime`)
- Algorithm doc: [MRD_Detection.md](../../../algorithms/Oncology/MRD_Detection.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MRD-001-Evidence.md](../../../Evidence/ONCO-MRD-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S185 / D185 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `timepoints` | array | Yes | One list of tracked markers per timepoint, in chronological order. |
| `positivityThreshold` | integer | No | Detected markers needed for a Positive timepoint (>= 1); library default 2. |
| `minSupportingReads` | integer | No | Minimum plasma mutant reads for a detected locus (>= 1); library default 1. |
| `genomeEquivalents` | integer | No | Sequenced haploid genome equivalents of each sample (>= 0); library default 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `timepoints` | array | One MRD result per timepoint, in input order. |
| `firstPositiveIndex` | integer | Index of the first Positive timepoint, or -1 when none is positive. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A timepoint holds no marker, or a marker has more mutant reads than covering reads. |
| 1001 | The positivity threshold or the minimum supporting reads is below 1. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Four timepoints, converting at the third

**User Prompt:**
> When does this patient become MRD-positive over four plasma timepoints?

**Expected Tool Call:**

```json
{
  "tool": "track_variants_over_time",
  "arguments": {
    "timepoints": [
      [
        {
          "chromosome": "chr1",
          "position": 100,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr2",
          "position": 200,
          "referenceAllele": "C",
          "alternateAllele": "G",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr3",
          "position": 300,
          "referenceAllele": "G",
          "alternateAllele": "A",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        }
      ],
      [
        {
          "chromosome": "chr1",
          "position": 100,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "plasmaAltReads": 4,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr2",
          "position": 200,
          "referenceAllele": "C",
          "alternateAllele": "G",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr3",
          "position": 300,
          "referenceAllele": "G",
          "alternateAllele": "A",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        }
      ],
      [
        {
          "chromosome": "chr1",
          "position": 100,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "plasmaAltReads": 4,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr2",
          "position": 200,
          "referenceAllele": "C",
          "alternateAllele": "G",
          "plasmaAltReads": 3,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr3",
          "position": 300,
          "referenceAllele": "G",
          "alternateAllele": "A",
          "plasmaAltReads": 0,
          "plasmaTotalReads": 200
        }
      ],
      [
        {
          "chromosome": "chr1",
          "position": 100,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "plasmaAltReads": 4,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr2",
          "position": 200,
          "referenceAllele": "C",
          "alternateAllele": "G",
          "plasmaAltReads": 3,
          "plasmaTotalReads": 200
        },
        {
          "chromosome": "chr3",
          "position": 300,
          "referenceAllele": "G",
          "alternateAllele": "A",
          "plasmaAltReads": 2,
          "plasmaTotalReads": 200
        }
      ]
    ]
  }
}
```

**Response:**

```json
{
  "timepoints": [
    {
      "timepointIndex": 0,
      "result": {
        "status": "Negative",
        "detectedVariantCount": 0,
        "trackedVariantCount": 3,
        "integratedMutantAlleleFraction": 0.0,
        "detectionProbability": 0.0
      }
    },
    {
      "timepointIndex": 1,
      "result": {
        "status": "Negative",
        "detectedVariantCount": 1,
        "trackedVariantCount": 3,
        "integratedMutantAlleleFraction": 0.006666666666666667,
        "detectionProbability": 0.0
      }
    },
    {
      "timepointIndex": 2,
      "result": {
        "status": "Positive",
        "detectedVariantCount": 2,
        "trackedVariantCount": 3,
        "integratedMutantAlleleFraction": 0.011666666666666667,
        "detectionProbability": 0.0
      }
    },
    {
      "timepointIndex": 3,
      "result": {
        "status": "Positive",
        "detectedVariantCount": 3,
        "trackedVariantCount": 3,
        "integratedMutantAlleleFraction": 0.015,
        "detectionProbability": 0.0
      }
    }
  ],
  "firstPositiveIndex": 2
}
```

TestSpec D185 (ONCO-MRD-001 M6): one detected marker at timepoint 1 is below the threshold of 2, so the conversion is at index 2.

## Performance

- **Time Complexity:** O(timepoints x markers)
- **Space Complexity:** O(timepoints)

## References

- Reinert, T. et al. (2019). Analysis of plasma cell-free DNA by ultradeep sequencing in patients with stages I to III colorectal cancer. *JAMA Oncology* 5(8):1124-1131.
- Wan, J. C. M. et al. (2020). ctDNA monitoring using patient-specific sequencing and integration of variant reads (INVAR). *Science Translational Medicine* 12(548):eaaz8084.

## See Also

- [detect_mrd](detect_mrd.md)
- [is_mrd_variant_detected](is_mrd_variant_detected.md)
