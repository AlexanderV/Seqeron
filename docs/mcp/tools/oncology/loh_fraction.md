# loh_fraction

Length-weighted fraction of one chromosome's covered length that is under loss of heterozygosity.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `loh_fraction` |
| **Tool Title** | Oncology — LOH Fraction |
| **Method ID** | `OncologyAnalyzer.CalculateLOHFraction` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.LohFraction` |
| **Backing Unit** | ONCO-LOH-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Sums the lengths of the chromosome's LOH segments and divides by the chromosome's total covered length, so the result is in `[0, 1]`. Only segments whose `chromosome` matches the `chromosome` argument **exactly (ordinal comparison)** are considered; a chromosome that the segments do not mention has no covered length and the fraction is 0.

`includeHomozygousDeletions` selects between the two published conventions: `true` (default, ASCAT / facets-suite) counts a homozygous deletion (minor 0 and major 0) as LOH, `false` (the scarHRD segment criterion used by [`detect_loh`](detect_loh.md)) requires a non-zero major copy number. Homozygous deletions stay in the denominator either way.

ONCO-LOH-001 Assumption 1 records that the aggregation into a 0-1 fraction is a definitional API choice: Abkevich 2012 and scarHRD define only the *count* of qualifying regions. The segment criterion itself (minor == 0 and major != 0) is fully source-backed.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.HrdLoh.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs) (`OncologyAnalyzer.CalculateLOHFraction`)
- MCP binding: [OncologyTools.HrdLoh.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.HrdLoh.cs) (`OncologyTools.LohFraction`)
- Algorithm doc: [Loss_Of_Heterozygosity.md](../../../algorithms/Oncology/Loss_Of_Heterozygosity.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-LOH-001-Evidence.md](../../../Evidence/ONCO-LOH-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-LOH-001.md](../../../../tests/TestSpecs/ONCO-LOH-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `segments` | object[] | Yes | — | Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0. |
| `chromosome` | string | Yes | — | Chromosome identifier to score, matched exactly (ordinal), e.g. chr1. |
| `includeHomozygousDeletions` | boolean | No | true | true (default, ASCAT / facets-suite): a homozygous deletion counts as LOH; false (scarHRD segment criterion): LOH requires a non-zero major copy number. Homozygous deletions stay in the denominator either way. |

### `segments[]` - allele-specific copy-number segment (`AlleleSpecificSegmentItem`)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `chromosome` | string | Yes | Chromosome identifier of the segment; matched ordinally. |
| `start` | integer | Yes | Segment start in base pairs. |
| `end` | integer | Yes | Segment end in base pairs; the length is `end - start`. |
| `majorCopyNumber` | integer | Yes | Copy number of the major allele (>= 0). |
| `minorCopyNumber` | integer | Yes | Copy number of the minor allele (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lohFraction` | number | Fraction of the chromosome's covered length under LOH, in [0, 1]. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `segments` is null, a segment is null, a copy number is negative, `start >= end`, or two segments of one chromosome overlap. |
| 1001 | `chromosome` is null, empty or whitespace ("A non-empty symbol is required."). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: chr1 partially under LOH -> 20 Mb / 60 Mb

**User Prompt:**
> What fraction of chromosome 1 is under LOH in this profile?

**Expected Tool Call:**

```json
{
  "tool": "loh_fraction",
  "arguments": {
    "segments": [
      {
        "chromosome": "1",
        "start": 0,
        "end": 20000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 0
      },
      {
        "chromosome": "1",
        "start": 20000000,
        "end": 60000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 1
      }
    ],
    "chromosome": "1"
  }
}
```

**Response:**

```json
{
  "lohFraction": 0.3333333333333333
}
```

20 Mb of 60 Mb covered length (ONCO-LOH-001 Evidence, "per-chromosome LOH fraction"; TestSpec MCP-ONCO-001 D147).

### Example 2: Chromosome wholly under LOH -> 1.0

**User Prompt:**
> And chromosome 3, which is one 40 Mb LOH segment?

**Expected Tool Call:**

```json
{
  "tool": "loh_fraction",
  "arguments": {
    "segments": [
      {
        "chromosome": "3",
        "start": 0,
        "end": 40000000,
        "majorCopyNumber": 1,
        "minorCopyNumber": 0
      }
    ],
    "chromosome": "3"
  }
}
```

**Response:**

```json
{
  "lohFraction": 1.0
}
```

40 Mb of 40 Mb (ONCO-LOH-001 Evidence, same dataset). Note that the whole-chromosome exclusion of the HRD-LOH *count* does not apply to the fraction.

## Performance

- **Time Complexity:** O(n) over the segments
- **Space Complexity:** O(1)

## References

- Abkevich, V. et al. (2012). Patterns of genomic loss of heterozygosity predict homologous recombination repair defects in epithelial ovarian cancer. *British Journal of Cancer* 107(10):1776-1782.
- Sztupinszki, Z. et al. scarHRD reference implementation (R): `R/calc.hrd.R`, `R/calc.ai_new.R`, `R/calc.lst.R`, `R/scar_score.R`.
- Van Loo, P. et al. (2010). Allele-specific copy number analysis of tumors. *PNAS* 107(39):16910-16915 (ASCAT); Shen, R. and Seshan, V. E. FACETS / facets-suite `R/copy-number-scores.R`.

## See Also

[detect_loh](detect_loh.md), [hrd_loh_score](hrd_loh_score.md), [detect_hrd](detect_hrd.md)
