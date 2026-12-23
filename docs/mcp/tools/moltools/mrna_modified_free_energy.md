# mrna_modified_free_energy

Free energy of a structure with pseudouridine.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_modified_free_energy` |
| **Method ID** | `MrnaModifiedNucleosides.CalculateFreeEnergy` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Free energy of an RNA secondary structure with pseudouridine: the Turner 2004 energy (Psi read as U) with every stack containing a Psi-A pair next to a Watson-Crick pair replaced by its Hudson, Bloomingdale and Znosko 2013 Table 3 value and every helix end facing a loop (exterior, multi, hairpin, interior except 1x1, bulge > 1) closed by Psi-A charged 0.31 instead of 0.45 kcal/mol (37 C only). Un-parameterised Psi contexts keep the Turner value and are counted. Omit dot_bracket to use the repository MFE structure of the unmodified sequence (upper bound of the modified MFE). m1Psi, m5C and 5moU are refused.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaModifiedNucleosides.cs#L232](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaModifiedNucleosides.cs#L232)
- Algorithm doc: [Mrna_Modified_Nucleosides](../../../algorithms/MolTools/Mrna_Modified_Nucleosides.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rna` | string | Yes | RNA sequence (DNA T read as U; case-insensitive). |
| `psi_positions` | integer[] | No | Psi positions, 0-based, each a U; omit for every U. |
| `dot_bracket` | string | No | Dot-bracket structure of the same length; omit for the MFE structure. |
| `nucleoside` | string | No | pseudouridine (default); m1psi, m5c, 5mou are refused. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `dotBracket` | string | Structure evaluated. |
| `unmodified` | number | Turner 2004 energy, Psi read as U (kcal/mol). |
| `delta` | number | Psi correction (kcal/mol, <= 0). |
| `modified` | number | unmodified + delta. |
| `replacedStacks` | integer | Stacks replaced by Table 3. |
| `replacedTerminals` | integer | Helix ends charged 0.31. |
| `unparameterisedStacks` | integer | Psi stacks not in Table 3 (kept at Turner). |

## Errors

| Code | Message |
|------|---------|
| 1001 | RNA cannot be null or empty. |
| 1002 | Position outside the sequence / parent base mismatch. |
| 1003 | No experimental nearest-neighbour parameters were opened for the requested nucleoside (NotSupported). |

## Examples

### Example 1

**User Prompt:**
> What does a pseudouridine at position 3 do to the hairpin GCAUACGGAAACGUAUGC?

**Expected Tool Call:**
```json
{"tool": "mrna_modified_free_energy", "arguments": {"rna": "GCAUACGGAAACGUAUGC", "psi_positions": [3], "dot_bracket": "(((((((....)))))))"}}
```

**Response (abridged):**
```json
{"delta": -2.47, "replacedStacks": 2, "replacedTerminals": 0}
```

## Performance

- **Time Complexity:** linear in the input size (plus the Turner evaluation / MFE for a missing dot_bracket).

## See Also

- [mrna_modified_substitute](mrna_modified_substitute.md)
- [mrna_modified_duplex_free_energy](mrna_modified_duplex_free_energy.md)
