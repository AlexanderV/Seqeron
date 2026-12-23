# mrna_linker_catalogue

List sourced epitope linkers and the pVACvector default spacers.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_linker_catalogue` |
| **Method ID** | `MrnaLinkerLibrary.Catalogue` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Lists the 21 sourced epitope linkers / spacers (Flexible, Rigid, CleavageDirecting, HelperEpitopeSpacer, DesignedSpacer, Candidate), each with the citation of an opened source, and the ordered 13-entry pVACvector default spacer list ("None" = no spacer). An optional `linker_class` filters the catalogue.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaLinker.cs#L93](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs#L93)
- Algorithm doc: [Mrna_Epitope_Linker_Library](../../../algorithms/MolTools/Mrna_Epitope_Linker_Library.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `linker_class` | string | No | Optional class filter: Flexible | Rigid | CleavageDirecting | HelperEpitopeSpacer | DesignedSpacer | Candidate (case-insensitive). Omit for all entries. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `linkers` | array | Entries {sequence, linkerClass, source}. |
| `pvacvectorDefaultSpacers` | string[] | pVACvector `--spacers` default list in published order, first entry `None`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown linker class 'X'. Expected: Flexible | Rigid | CleavageDirecting | HelperEpitopeSpacer | DesignedSpacer | Candidate. |

## Examples

### Example 1

**User Prompt:**
> List the rigid epitope linkers with their sources.

**Expected Tool Call:**
```json
{"tool": "mrna_linker_catalogue", "arguments": {"linker_class": "Rigid"}}
```

**Response (abridged):**
```json
{"linkers": [{"sequence": "EAAAK", "linkerClass": "Rigid", "source": "Chen, Zaro, Shen 2013, Adv Drug Deliv Rev 65:1357 (Arai 2001)"}], "pvacvectorDefaultSpacers": ["None", "AAY", "HHHH", "GGS", "GPGPG", "HHAA", "AAL", "HH", "HHC", "HHH", "HHHD", "HHL", "HHHC"]}
```

## Performance

- **Time Complexity:** linear in the output size.

## See Also

- [mrna_linker_join](mrna_linker_join.md)
