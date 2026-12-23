# classify_who_chip_driver

Whether a mutation is a WHO 2022 clonal-haematopoiesis driver.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `classify_who_chip_driver` |
| **Title** | Oncology — Classify WHO CHIP Driver |
| **Method ID** | `OncologyAnalyzer.ClassifyWhoChipDriver` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClassifyWhoChipDriver` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Applies the per-gene WHO 2022 driver criteria to one protein-level mutation. A gene may be listed with hotspot residues (DNMT3A R882), with any truncating change, or with a change in a particular exon range, so the mutation class, residue range and exon all take part.

The three verdicts are `Driver`, `NotDriver` and `Undetermined` - the last when the gene's criterion needs information the mutation does not carry (an exon-range criterion with no exon, for instance). An absent gene is simply `NotDriver`.

`mutation.class` is matched case-insensitively against the library's mutation classes; an unknown name is rejected with the allowed names listed.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.ClassifyWhoChipDriver`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.ClassifyWhoChipDriver`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S052 / D052 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `gene` | string | Yes | HGNC gene symbol the mutation falls in; a variant without a gene cannot meet any per-gene criterion. |
| `mutation` | object | Yes | The protein-level mutation: class, residue range, substitution residues and exon. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `status` | string | WHO driver status: Driver, NotDriver or Undetermined. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown mutation-class name; the allowed names are listed in the message. |
| 1001 | The last residue is below the first, or a residue index is not positive. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: DNMT3A R882H is a hotspot driver

**User Prompt:**
> Is DNMT3A R882H a WHO CHIP driver?

**Expected Tool Call:**

```json
{
  "tool": "classify_who_chip_driver",
  "arguments": {
    "gene": "DNMT3A",
    "mutation": {
      "class": "Missense",
      "firstResidue": 882,
      "referenceResidue": "R",
      "alternateResidues": "H"
    }
  }
}
```

**Response:**

```json
{
  "status": "Driver"
}
```

TestSpec D052 (ONCO-CHIP-001 W1): R882 is the DNMT3A hotspot; A351V in the same gene is `NotDriver`.

### Example 2: An ASXL1 frameshift in exon 12

**Expected Tool Call:**

```json
{
  "tool": "classify_who_chip_driver",
  "arguments": {
    "gene": "ASXL1",
    "mutation": {
      "class": "Frameshift",
      "firstResidue": 646,
      "exon": 12
    }
  }
}
```

**Response:**

```json
{
  "status": "Driver"
}
```

TestSpec D052 (ONCO-CHIP-001 W1): ASXL1 is listed for truncating changes in its last exon; a missense at the same residue is `NotDriver` and a nonsense in exon 4 is too.

### Example 3: A criterion that cannot be evaluated

**Expected Tool Call:**

```json
{
  "tool": "classify_who_chip_driver",
  "arguments": {
    "gene": "ASXL1",
    "mutation": {
      "class": "Frameshift",
      "firstResidue": 646
    }
  }
}
```

**Response:**

```json
{
  "status": "Undetermined"
}
```

TestSpec D052 (ONCO-CHIP-001 W2): the ASXL1 criterion is exon-dependent and no exon was supplied, so the verdict is withheld rather than guessed.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Khoury, J. D. et al. (2022). The 5th edition of the World Health Organization Classification of Haematolymphoid Tumours: Myeloid and Histiocytic/Dendritic Neoplasms. *Leukemia* 36(7):1703-1719.
- Steensma, D. P. et al. (2015). Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9-16.

## See Also

- [identify_who_chip_drivers](identify_who_chip_drivers.md)
- [identify_chip_variants](identify_chip_variants.md)
