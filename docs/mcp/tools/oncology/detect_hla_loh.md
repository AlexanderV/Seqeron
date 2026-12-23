# detect_hla_loh

LOHHLA's allele-specific HLA loss-of-heterozygosity call from two allele copy numbers.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `detect_hla_loh` |
| **Tool Title** | Oncology — Detect HLA LOH |
| **Method ID** | `OncologyAnalyzer.DetectHlaLoh` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.DetectHlaLoh` |
| **Backing Unit** | ONCO-HLA-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

LOHHLA calls allele-specific HLA LOH when **exactly one** allele sits below copy number 0.5 **and** the allelic-imbalance p value is below 0.01. Both thresholds are strict `<`, and both must hold: a low copy number without a significant imbalance is copy-number noise, not LOH.

Both alleles below 0.5 is a **homozygous deletion** of the locus, not allele-specific loss, so `lostAllele` is `Both` and `isLoh` is false. A raw LOHHLA copy number may be negative, which the tool accepts.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.ClinicalMisc.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs) (`OncologyAnalyzer.DetectHlaLoh`)
- MCP binding: [OncologyTools.ActionabilityHlaSv.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.ActionabilityHlaSv.cs) (`OncologyTools.DetectHlaLoh`)
- Algorithm doc: [HLA_Nomenclature_And_Allele_Specific_LOH.md](../../../algorithms/Oncology/HLA_Nomenclature_And_Allele_Specific_LOH.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HLA-001-Evidence.md](../../../Evidence/ONCO-HLA-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-HLA-001.md](../../../../tests/TestSpecs/ONCO-HLA-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `alleleCopyNumber` | object | Yes | — | The two alleles with their copy numbers and the allelic-imbalance p value in [0, 1]. |

### `alleleCopyNumber` object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `allele1` | string | Yes | Name of the first allele. |
| `allele1CopyNumber` | number | Yes | LOHHLA copy number of the first allele; may be negative. |
| `allele2` | string | Yes | Name of the second allele. |
| `allele2CopyNumber` | number | Yes | LOHHLA copy number of the second allele; may be negative. |
| `allelicImbalancePValue` | number | Yes | Allelic-imbalance p value in `[0, 1]`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isLoh` | boolean | Whether allele-specific LOH is called. |
| `lostAllele` | string | Which allele is below the copy-number threshold: `None`, `Allele1`, `Allele2` or `Both`. |
| `allelicImbalanceSignificant` | boolean | Whether the p value is below 0.01. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `alleleCopyNumber` is null, or an allele name is empty or whitespace. |
| 1001 | A copy number is not finite, or `allelicImbalancePValue` is not finite or outside [0, 1]. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Allele 2 lost

**User Prompt:**
> Is this HLA locus subject to allele-specific LOH?

**Expected Tool Call:**

```json
{
  "tool": "detect_hla_loh",
  "arguments": {
    "alleleCopyNumber": {
      "allele1": "HLA-A*02:01",
      "allele1CopyNumber": 1.2,
      "allele2": "HLA-A*24:02",
      "allele2CopyNumber": 0.3,
      "allelicImbalancePValue": 0.001
    }
  }
}
```

**Response:**

```json
{
  "isLoh": true,
  "lostAllele": "Allele2",
  "allelicImbalanceSignificant": true
}
```

Exactly one allele is below 0.5 and the imbalance p value is below 0.01, so LOHHLA calls the second allele lost (MCP-ONCO-001 Evidence, HLA LOH rows; McGranahan et al. 2017 STAR Methods).

### Example 2: A low copy number without a significant imbalance

**User Prompt:**
> And with a p value of 0.2?

**Expected Tool Call:**

```json
{
  "tool": "detect_hla_loh",
  "arguments": {
    "alleleCopyNumber": {
      "allele1": "HLA-A*02:01",
      "allele1CopyNumber": 1.2,
      "allele2": "HLA-A*24:02",
      "allele2CopyNumber": 0.3,
      "allelicImbalancePValue": 0.2
    }
  }
}
```

**Response:**

```json
{
  "isLoh": false,
  "lostAllele": "Allele2",
  "allelicImbalanceSignificant": false
}
```

The allele is still the one below the threshold, but without a significant imbalance the locus is not called: both conditions must hold (McGranahan et al. 2017).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- McGranahan, N. et al. (2017). Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. *Cell* 171(6):1259-1271 (LOHHLA).

## See Also

[estimate_hla_allele_loss](estimate_hla_allele_loss.md), [find_hla_mismatch_sites](find_hla_mismatch_sites.md), [parse_hla_allele](parse_hla_allele.md)
