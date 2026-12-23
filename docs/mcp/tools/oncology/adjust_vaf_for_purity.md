# adjust_vaf_for_purity

Purity- and copy-number-corrected variant allele fraction (multiplicity times cancer-cell fraction).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `adjust_vaf_for_purity` |
| **Tool Title** | Oncology — Adjust VAF for Purity |
| **Method ID** | `OncologyAnalyzer.AdjustVAFForPurity` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.AdjustVafForPurity` |
| **Backing Unit** | ONCO-VAF-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

An observed allele fraction mixes tumour and normal DNA. This tool inverts the ABSOLUTE mixture model and returns the **mutant copy number** of the locus, i.e. multiplicity times cancer-cell fraction: `adjustedVaf = vaf * (purity * ploidy + normalCopyNumber * (1 - purity)) / purity`. For a clonal, single-copy mutation in a diploid locus the value is 1.

`ploidy` is the **total tumour copy number at the locus**, not the genome ploidy, and `normalCopyNumber` is the copy number of the same locus in the normal cells - 2 by default, 1 for a hemizygous locus such as chromosome X in a male sample. `purity` must be in `(0, 1]` because the correction divides by it.

The closed form is the McGranahan / Tarabichi cancer-cell-fraction formula recorded in ONCO-CCF-001 Evidence; MCP-ONCO-001 Evidence S7 notes that the CNAqc vignette does not state it in closed form in the portion that could be opened, so the values used in the tests are that unit's hand derivations.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.AdjustVAFForPurity`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.AdjustVafForPurity`)
- Algorithm doc: [Variant_Allele_Frequency.md](../../../algorithms/Oncology/Variant_Allele_Frequency.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-VAF-001-Evidence.md](../../../Evidence/ONCO-VAF-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-VAF-001.md](../../../../tests/TestSpecs/ONCO-VAF-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `vaf` | number | Yes | — | Observed variant allele fraction in [0, 1]. |
| `purity` | number | Yes | — | Tumour purity in (0, 1]; the correction divides by it. |
| `ploidy` | number | Yes | — | Total tumour copy number at the locus (finite, > 0), e.g. 2 for a diploid locus. |
| `normalCopyNumber` | number | No | 2 (diploid) | Copy number of the locus in normal cells (finite, > 0); omit for the diploid default of 2, e.g. 1 for a hemizygous locus such as chromosome X in a male sample. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `adjustedVaf` | number | The purity / copy-number-corrected mutant copy number (multiplicity x CCF). |

## Errors

| Code | Message |
|------|---------|
| 1001 | `vaf` outside [0, 1]; `purity` outside (0, 1]; `ploidy` or `normalCopyNumber` not finite or not positive. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Clonal single-copy mutation in a diploid locus

**User Prompt:**
> Correct a VAF of 0.40 for 80 % purity at a diploid locus.

**Expected Tool Call:**

```json
{
  "tool": "adjust_vaf_for_purity",
  "arguments": {
    "vaf": 0.4,
    "purity": 0.8,
    "ploidy": 2
  }
}
```

**Response:**

```json
{
  "adjustedVaf": 1.0
}
```

`0.40 * (0.80 * 2 + 2 * 0.20) / 0.80 = 1.0` - one mutant copy in every tumour cell (TestSpec MCP-ONCO-001 S-2 / D001; ONCO-CCF-001 Evidence hand derivation, MCP-ONCO-001 Evidence S7 CNAqc row).

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Carter, S. L. et al. (2012). Absolute quantification of somatic DNA alterations in human cancer. *Nature Biotechnology* 30(5):413-421 (ABSOLUTE).
- McGranahan, N. et al. (2015). Clonal status of actionable driver events and the timing of mutational processes in cancer evolution. *Science Translational Medicine* 7(283):283ra54; Tarabichi, M. et al. (2021). A practical guide to cancer subclonal reconstruction from DNA sequencing. *Nature Methods* 18(2):144-155.

## See Also

[variant_allele_fraction](variant_allele_fraction.md), [vaf_confidence_interval](vaf_confidence_interval.md)
