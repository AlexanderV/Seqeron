# estimate_hla_allele_loss

LOHHLA's allele-specific HLA copy numbers, allelic-imbalance tests and LOH call from per-position depths.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `estimate_hla_allele_loss` |
| **Tool Title** | Oncology — Estimate HLA Allele Loss |
| **Method ID** | `OncologyAnalyzer.EstimateHlaAlleleLoss` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.EstimateHlaAlleleLoss` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

The full LOHHLA estimate for one HLA locus. Per allele it reports **four** copy-number estimates - binned or per site, each with or without the B-allele fraction - each with its 95 % t interval, plus the median log ratio. Across the two alleles it reports the paired and unpaired allelic-imbalance p values (over the mismatch sites, and again over all reads) and, when purity and ploidy are given, the LOH call of [`detect_hla_loh`](detect_hla_loh.md).

**Without `tumorPurity` and `tumorPloidy` only the imbalance is tested** - the copy-number estimates need both - and `loh` is null. The two must be given together.

A locus LOHHLA **cannot** assess is reported with the reason in `assessment` rather than as an error: `NoMismatchSites` (no mismatch sites, or the two allele names are equal - the homozygous case), `NoCoveredPosition` (no position passes the depth filter), `NoCoveredMismatchSite` (no mismatch site is covered). `warnings` carries LOHHLA's own advisories (`None`, `FewMismatchSites`, `CheckAllele1Type`, `CheckAllele2Type`, or several joined by `, `).

**Constant coverage gives no p value at all** - R's `t.test` gives none for a sample without variance - so the p values are JSON `null` in that case rather than 0 or 1 (INV-7).

`minimumNormalDepth` is the depth a position must **EXCEED** (LOHHLA's default 30), not merely reach. `hasMatchedNormal = false` gives every position the smallest passing depth, LOHHLA's unmatched-normal path.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.EstimateHlaAlleleLoss`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.EstimateHlaAlleleLoss`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `allele1` | object | Yes | — | Coverage of the first allele: one tumour and normal depth per covered position. |
| `allele2` | object | Yes | — | Coverage of the second allele: one tumour and normal depth per covered position. |
| `mismatchSites` | object[] | Yes | — | The mismatch sites that tell the two alleles apart, as 1-based positions in each allele. |
| `tumorPurity` | number \| null | No | — | Tumour purity in (0, 1]; must be given together with the ploidy, omit both to test the imbalance only. |
| `tumorPloidy` | number \| null | No | — | Tumour ploidy (> 0); must be given together with the purity. |
| `librarySizeFactor` | number | No | 1.0 | LOHHLA library-size normalisation factor (> 0; default 1). |
| `minimumNormalDepth` | integer | No | 30 | Smallest normal depth a position must EXCEED to be used (>= 0; LOHHLA's default is 30). |
| `binSize` | integer | No | 150 | Size of the LOHHLA coverage bins (> 0; default 150). |
| `binSummary` | string \| null | No | — | How a bin summarises its mismatch sites, case-insensitive: FirstSite (default) or SiteMedian. |
| `hasMatchedNormal` | boolean | No | true | Whether a matched normal was sequenced; false gives every position the smallest passing depth. |

### `allele1` / `allele2` object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `allele` | string | Yes | The allele name. |
| `depths` | object[] | Yes | One `{ position, tumorDepth, normalDepth }` per covered position. |
| `uniqueReadDepths` | object[] | Yes | The same, counting only reads unique to this allele. |

### `mismatchSites[]` item

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `position1` | integer | Yes | 1-based position in the first allele. |
| `position2` | integer | Yes | 1-based position in the second allele. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `assessment` | string | `Assessed`, or the reason the locus could not be assessed: `NoMismatchSites`, `NoCoveredPosition`, `NoCoveredMismatchSite`. |
| `warnings` | string | LOHHLA advisories: `None`, `FewMismatchSites`, `CheckAllele1Type`, `CheckAllele2Type`, or several joined by `, `. |
| `coveredMismatchSites` | integer | Mismatch sites covered in both alleles. |
| `supportingSitePercent` | number \| null | Percentage of sites supporting the majority direction; null when undefined. |
| `allele1MedianLogR` | number \| null | Median log2 tumour/normal ratio of the first allele. |
| `allele2MedianLogR` | number \| null | Median log2 tumour/normal ratio of the second allele. |
| `lowerCoverageAllele` | string | Which allele has the lower coverage: `None`, `Allele1`, `Allele2` or `Both`. |
| `allele1CopyNumbers` | object | The four estimates of the first allele: `binnedWithBaf`, `binnedWithoutBaf`, `perSiteWithBaf`, `perSiteWithoutBaf`, each `{ copyNumber, lower, upper }` or null. |
| `allele2CopyNumbers` | object | The same four estimates for the second allele. |
| `allelicImbalancePValue` | number \| null | Paired t-test p value over the mismatch sites; null when the test gives none. |
| `unpairedPValue` | number \| null | Unpaired t-test p value over the mismatch sites. |
| `allReadsPairedPValue` | number \| null | Paired p value over all reads. |
| `allReadsUnpairedPValue` | number \| null | Unpaired p value over all reads. |
| `loh` | object \| null | The LOH call (`isLoh`, `lostAllele`, `allelicImbalanceSignificant`); null when purity and ploidy were not given. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `allele1`, `allele2`, `mismatchSites`, a depth list or one of its items is null. |
| 1001 | An allele name is empty or whitespace, or a depth is negative. |
| 1001 | `tumorPurity` given without `tumorPloidy` or vice versa, `tumorPurity` outside (0, 1], or `tumorPloidy` not positive. |
| 1001 | `librarySizeFactor` not positive, `minimumNormalDepth` negative, or `binSize` not positive. |
| 1001 | `binSummary` is not one of `FirstSite`, `SiteMedian` (the message lists the allowed names). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: A homozygous locus LOHHLA cannot assess

**User Prompt:**
> Estimate HLA allele loss for this locus - there are no mismatch sites.

**Expected Tool Call:**

```json
{
  "tool": "estimate_hla_allele_loss",
  "arguments": {
    "allele1": {
      "allele": "HLA-A*02:01",
      "depths": [
        {
          "position": 1,
          "tumorDepth": 80,
          "normalDepth": 60
        }
      ],
      "uniqueReadDepths": [
        {
          "position": 1,
          "tumorDepth": 40,
          "normalDepth": 35
        }
      ]
    },
    "allele2": {
      "allele": "HLA-A*24:02",
      "depths": [
        {
          "position": 1,
          "tumorDepth": 75,
          "normalDepth": 62
        }
      ],
      "uniqueReadDepths": [
        {
          "position": 1,
          "tumorDepth": 38,
          "normalDepth": 36
        }
      ]
    },
    "mismatchSites": []
  }
}
```

**Response:**

```json
{
  "assessment": "NoMismatchSites",
  "warnings": "None",
  "coveredMismatchSites": 0,
  "supportingSitePercent": null,
  "allele1MedianLogR": null,
  "allele2MedianLogR": null,
  "lowerCoverageAllele": "None",
  "allele1CopyNumbers": {
    "binnedWithBaf": null,
    "binnedWithoutBaf": null,
    "perSiteWithBaf": null,
    "perSiteWithoutBaf": null
  },
  "allele2CopyNumbers": {
    "binnedWithBaf": null,
    "binnedWithoutBaf": null,
    "perSiteWithBaf": null,
    "perSiteWithoutBaf": null
  },
  "allelicImbalancePValue": null,
  "unpairedPValue": null,
  "allReadsPairedPValue": null,
  "allReadsUnpairedPValue": null,
  "loh": null
}
```

With no mismatch site nothing tells the two alleles apart, so LOHHLA reports the reason instead of a number: every estimate, p value and the LOH call are JSON `null`, and `assessment` is `NoMismatchSites` (MCP-ONCO-001 Evidence, LOHHLA not-assessed rows; McGranahan et al. 2017). The same assessment is returned when the two allele names are equal - the homozygous locus.

## Performance

- **Time Complexity:** O(positions + mismatch sites) per allele, plus O(bins) for the binned estimates
- **Space Complexity:** O(positions)

## References

- McGranahan, N. et al. (2017). Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. *Cell* 171(6):1259-1271 (LOHHLA).

## See Also

[detect_hla_loh](detect_hla_loh.md), [find_hla_mismatch_sites](find_hla_mismatch_sites.md), [count_hla_unique_reads](count_hla_unique_reads.md)
