# calculate_tmb_from_somatic_calls

Tumour mutational burden counted from classified somatic calls.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `calculate_tmb_from_somatic_calls` |
| **Title** | Oncology — TMB from Somatic Calls |
| **Method ID** | `OncologyAnalyzer.CalculateTMB` |
| **Binding** | `OncologyTools.CalculateTmbFromSomaticCalls` |
| **Backing unit** | ONCO-TMB-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Counts the calls whose `status` is `Somatic` and divides that count by the region size, so germline and not-detected calls never enter the numerator. The input is the result shape of `call_somatic_mutations`, which can therefore be fed back unchanged (Evidence rule 7, "JSON in, JSON out").

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.TmbMsi.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.TmbMsi.cs) (`OncologyTools.CalculateTmbFromSomaticCalls`)
- Library source: [OncologyAnalyzer.TmbMsi.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs) (`OncologyAnalyzer.CalculateTMB`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S024 / D024)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `calls` | object[] | Yes | Classified calls; germline and not-detected calls are excluded from the numerator. |
| `targetRegionMb` | number | Yes | Size of the sequenced coding region in megabases (finite, > 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tmbPerMb` | number | Tumour mutational burden in mutations per megabase. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null call list or null entry; unknown status name; target region size that is zero, negative or not finite. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: 3 somatic + 1 germline + 1 not-detected over 1.0 Mb (TestSpec D024)

**User Prompt:**
> Compute the TMB from these somatic calls over a 1 Mb panel.

**Expected Tool Call:**

```json
{
  "tool": "calculate_tmb_from_somatic_calls",
  "arguments": {
    "calls": [
      {
        "variant": {
          "chromosome": "chr1",
          "position": 100,
          "referenceAllele": "A",
          "alternateAllele": "G",
          "tumorAltReads": 25,
          "tumorTotalReads": 100,
          "normalAltReads": 0,
          "normalTotalReads": 100
        },
        "tumorVaf": 0.25,
        "normalVaf": 0.0,
        "status": "Somatic",
        "somaticScore": 0.25
      },
      {
        "variant": {
          "chromosome": "chr1",
          "position": 200,
          "referenceAllele": "C",
          "alternateAllele": "T",
          "tumorAltReads": 30,
          "tumorTotalReads": 100,
          "normalAltReads": 0,
          "normalTotalReads": 100
        },
        "tumorVaf": 0.3,
        "normalVaf": 0.0,
        "status": "Somatic",
        "somaticScore": 0.3
      },
      {
        "variant": {
          "chromosome": "chr2",
          "position": 300,
          "referenceAllele": "G",
          "alternateAllele": "A",
          "tumorAltReads": 20,
          "tumorTotalReads": 100,
          "normalAltReads": 0,
          "normalTotalReads": 100
        },
        "tumorVaf": 0.2,
        "normalVaf": 0.0,
        "status": "Somatic",
        "somaticScore": 0.2
      },
      {
        "variant": {
          "chromosome": "chr2",
          "position": 400,
          "referenceAllele": "T",
          "alternateAllele": "C",
          "tumorAltReads": 48,
          "tumorTotalReads": 100,
          "normalAltReads": 50,
          "normalTotalReads": 100
        },
        "tumorVaf": 0.48,
        "normalVaf": 0.5,
        "status": "Germline",
        "somaticScore": 0.0
      },
      {
        "variant": {
          "chromosome": "chr3",
          "position": 500,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "tumorAltReads": 0,
          "tumorTotalReads": 100,
          "normalAltReads": 0,
          "normalTotalReads": 100
        },
        "tumorVaf": 0.0,
        "normalVaf": 0.0,
        "status": "NotDetected",
        "somaticScore": 0.0
      }
    ],
    "targetRegionMb": 1.0
  }
}
```

**Response:**

```json
{
  "tmbPerMb": 3.0
}
```

Only the three `Somatic` calls count: 3 / 1.0 Mb = 3.0 mut/Mb (TestSpec D024, ONCO-TMB-001 M10).

## Performance

- **Time Complexity:** O(n) in the calls
- **Space Complexity:** O(n) for the shaped call array

## References

- Chalmers, Z. R. et al. (2017). Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. *Genome Medicine* 9:34.
- Saunders, C. T. et al. (2012). Strelka. *Bioinformatics* 28(14):1811-1817.

## See Also

- [calculate_tmb](calculate_tmb.md), [calculate_tmb_from_variants](calculate_tmb_from_variants.md), [classify_tmb](classify_tmb.md)
