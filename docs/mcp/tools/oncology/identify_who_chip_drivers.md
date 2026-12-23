# identify_who_chip_drivers

Select the variants that are WHO 2022 CHIP drivers above the allele-fraction threshold.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_who_chip_drivers` |
| **Title** | Oncology — Identify WHO CHIP Drivers |
| **Method ID** | `OncologyAnalyzer.IdentifyWhoChipDrivers` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyWhoChipDrivers` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Runs the WHO 2022 driver criteria over a list of candidates and keeps those that are drivers and clear the allele-fraction threshold. The threshold is the 2 % of the CHIP definition, doubled to 4 % for X-linked genes when `isMale` is true, since a single active X chromosome doubles the apparent allele fraction of a clone of a given size.

`isMale` has no default: the X-linked threshold cannot be chosen without it.

The surviving variants are returned in input order, without their mutation annotation.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.IdentifyWhoChipDrivers`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.IdentifyWhoChipDrivers`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S133 / D133 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | The candidates, each a variant with its allele fraction and the protein-level mutation it encodes. |
| `isMale` | boolean | Yes | true applies the 4 % threshold to X-linked genes; false applies 2 % to every gene. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | The WHO driver variants above the threshold, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown mutation-class name; the allowed names are listed in the message. |
| 1001 | A fraction in [0, 1] is required. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: A male sample: the X-linked 3 % clone drops out

**User Prompt:**
> Which of these five candidates are WHO CHIP drivers in a male patient?

**Expected Tool Call:**

```json
{
  "tool": "identify_who_chip_drivers",
  "arguments": {
    "variants": [
      {
        "variant": {
          "chromosome": "chr2",
          "position": 1,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "gene": "DNMT3A",
          "vaf": 0.02
        },
        "mutation": {
          "class": "Missense",
          "firstResidue": 882,
          "referenceResidue": "R",
          "alternateResidues": "H"
        }
      },
      {
        "variant": {
          "chromosome": "chr2",
          "position": 2,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "gene": "DNMT3A",
          "vaf": 0.019
        },
        "mutation": {
          "class": "Missense",
          "firstResidue": 882,
          "referenceResidue": "R",
          "alternateResidues": "H"
        }
      },
      {
        "variant": {
          "chromosome": "chr2",
          "position": 3,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "gene": "DNMT3A",
          "vaf": 0.3
        },
        "mutation": {
          "class": "Missense",
          "firstResidue": 351,
          "referenceResidue": "A",
          "alternateResidues": "V"
        }
      },
      {
        "variant": {
          "chromosome": "chrX",
          "position": 4,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "gene": "BCOR",
          "vaf": 0.03
        },
        "mutation": {
          "class": "Frameshift"
        }
      },
      {
        "variant": {
          "chromosome": "X",
          "position": 5,
          "referenceAllele": "A",
          "alternateAllele": "T",
          "gene": "STAG2",
          "vaf": 0.04
        },
        "mutation": {
          "class": "Frameshift"
        }
      }
    ],
    "isMale": true
  }
}
```

**Response:**

```json
{
  "variants": [
    {
      "chromosome": "chr2",
      "position": 1,
      "referenceAllele": "A",
      "alternateAllele": "T",
      "gene": "DNMT3A",
      "vaf": 0.02,
      "altReads": 0
    },
    {
      "chromosome": "X",
      "position": 5,
      "referenceAllele": "A",
      "alternateAllele": "T",
      "gene": "STAG2",
      "vaf": 0.04,
      "altReads": 0
    }
  ]
}
```

TestSpec D133 (ONCO-CHIP-001 W3): DNMT3A R882H at exactly 2 % passes; the same change at 1.9 % does not; A351V is not a driver mutation; the X-linked BCOR frameshift at 3 % clears 2 % but not the male 4 % threshold, while STAG2 at exactly 4 % does. With `isMale` false the BCOR variant is kept as well.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Khoury, J. D. et al. (2022). The 5th edition of the World Health Organization Classification of Haematolymphoid Tumours: Myeloid and Histiocytic/Dendritic Neoplasms. *Leukemia* 36(7):1703-1719.
- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.

## See Also

- [classify_who_chip_driver](classify_who_chip_driver.md)
- [identify_chip_variants](identify_chip_variants.md)
